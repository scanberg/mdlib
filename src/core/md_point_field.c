#include <core/md_point_field.h>

#include <core/md_allocator.h>
#include <core/md_array.h>
#include <core/md_common.h>
#include <core/md_log.h>
#include <core/md_spatial_acc.h>
#include <core/md_vec_math.h>

#include <float.h>
#include <math.h>

#define DIM_MAX    128          // Cells along a side
#define KERNEL_CUT 9.21f        // Where w d^2 is more than that a point is taken as out of reach: exp(-9.21) is 1e-4
#define REACH_MIN  0.1f
#define REACH_MAX  8.0f
#define AREA_EPS   1.0e-6       // Of the largest one: less than that is none
#define NEAREST_MAX 4.0         // How far the nearest point is looked for
#define STEPS_MAX  10000

typedef struct {
    uint32_t i, j;
    double   weight;
} edge_t;

typedef struct {
    const double* area;
    double  eps;                // Of the kernel
    md_array(edge_t) edges;
    md_allocator_i* alloc;
} graph_t;

static void graph_add(const uint32_t* i, const uint32_t* j, const float* d2, size_t count, void* user) {
    graph_t* g = user;
    const double norm = 1.0 / (4.0 * MD_PI * g->eps * g->eps);
    for (size_t k = 0; k < count; ++k) {
        const edge_t e = {i[k], j[k], norm * g->area[i[k]] * g->area[j[k]] * exp(-(double)d2[k] / (4.0 * g->eps))};
        md_array_push(g->edges, e, g->alloc);
    }
}

static void pairs_within(const md_float3_t* xyz, size_t count, double cutoff, md_spatial_acc_pair_callback_t fn, void* user) {
    md_spatial_acc_t acc = {.alloc = md_get_heap_allocator()};
    md_spatial_acc_init(&acc, &(md_spatial_acc_desc_t){.xyz = xyz[0].elem, .count = count, .cutoff = cutoff});
    md_spatial_acc_for_each_internal_pair_within_cutoff(&acc, cutoff, fn, user);
    md_spatial_acc_free(&acc);
}

// The heat equation over the points until it is as wide as 'width': the Laplacian of a point cloud (Belkin, Sun and Wang, "Constructing
// Laplace operator from point clouds in R^d", 2009) with a kernel of eps = h^2 / 2 out to 2.5 h, as fluxes between the points: what one
// loses the other one gets, a_i dv_i/dt = sum_j W_ij (v_j - v_i), so that sum a v stays. Explicit steps, as many as it is stable with
static void diffuse(double* value, const md_float3_t* xyz, const double* area, size_t count, double spacing, double width) {
    if (count < 2 || !(width > 0.0) || !(spacing > 0.0)) return;
    md_allocator_i* heap = md_get_heap_allocator();
    graph_t g = {.area = area, .eps = 0.5 * spacing * spacing, .alloc = heap};
    pairs_within(xyz, count, 2.5 * spacing, graph_add, &g);
    const size_t edge_count = md_array_size(g.edges);
    if (edge_count == 0) return;

    double* flux = md_alloc(heap, sizeof(double) * count);
    md_memset(flux, 0, sizeof(double) * count);
    for (size_t e = 0; e < edge_count; ++e) {
        flux[g.edges[e].i] += g.edges[e].weight;
        flux[g.edges[e].j] += g.edges[e].weight;
    }
    // Stable while no point gives away more than it has: dt sum_j W_ij / a_i <= 1
    double rate = 0.0, before = 0.0, after = 0.0;
    for (size_t i = 0; i < count; ++i) {
        rate    = MD_MAX(rate, flux[i] / area[i]);
        before += area[i] * value[i];
    }
    const double time  = 0.5 * width * width;
    const int    steps = MD_CLAMP((int)MD_MIN(ceil(time * rate / 0.9), (double)STEPS_MAX), 1, STEPS_MAX);
    const double dt    = time / steps;
    for (int s = 0; s < steps; ++s) {
        md_memset(flux, 0, sizeof(double) * count);
        for (size_t e = 0; e < edge_count; ++e) {
            const edge_t edge = g.edges[e];
            const double f = edge.weight * (value[edge.j] - value[edge.i]);
            flux[edge.i] += f;
            flux[edge.j] -= f;
        }
        for (size_t i = 0; i < count; ++i) value[i] += dt * flux[i] / area[i];
    }
    for (size_t i = 0; i < count; ++i) after += area[i] * value[i];
    MD_LOG_DEBUG("Values smoothed over a width of %.2f: %zu points, %zu pairs, %d steps, their sum kept to %.1e", width, count, edge_count, steps, before != 0.0 ? fabs(after / before - 1.0) : fabs(after));

    md_free(heap, flux, sizeof(double) * count);
    md_array_free(g.edges, heap);
}

static void nearest_add(const uint32_t* i, const uint32_t* j, const float* d2, size_t count, void* user) {
    float* nearest = user;
    for (size_t k = 0; k < count; ++k) {
        nearest[i[k]] = MD_MIN(nearest[i[k]], d2[k]);
        nearest[j[k]] = MD_MIN(nearest[j[k]], d2[k]);
    }
}

// The mean distance to the nearest one
static double nearest_mean(const md_float3_t* xyz, size_t count) {
    md_allocator_i* heap = md_get_heap_allocator();
    float* nearest = md_alloc(heap, sizeof(float) * count);
    for (size_t i = 0; i < count; ++i) nearest[i] = FLT_MAX;
    pairs_within(xyz, count, NEAREST_MAX, nearest_add, nearest);
    double sum = 0.0;
    size_t n = 0;
    for (size_t i = 0; i < count; ++i) {
        if (nearest[i] == FLT_MAX) continue;
        sum += sqrt((double)nearest[i]);
        n += 1;
    }
    md_free(heap, nearest, sizeof(float) * count);
    return n > 0 ? sum / (double)n : 1.0;
}

static size_t cell_at(int out[3], const md_point_field_t* f, md_float3_t x) {
    for (int k = 0; k < 3; ++k) out[k] = (int)MD_CLAMP(floorf((x.elem[k] - f->origin.elem[k]) / f->cell_size), 0.0f, (float)(f->dim[k] - 1));
    return ((size_t)out[2] * f->dim[1] + out[1]) * f->dim[0] + out[0];
}

void md_point_field_init(md_point_field_t* out, const md_point_field_desc_t* desc, md_allocator_i* alloc) {
    MD_ASSERT(out && desc && alloc);
    *out = (md_point_field_t){.alloc = alloc};
    if (desc->count == 0 || !desc->xyz || !desc->value) return;
    md_allocator_i* heap = md_get_heap_allocator();

    // Those that take part
    double area_max = 0.0;
    for (size_t i = 0; desc->area && i < desc->count; ++i) {
        if (isfinite(desc->area[i])) area_max = MD_MAX(area_max, (double)desc->area[i]);
    }
    md_array(md_float3_t) xyz   = 0;
    md_array(double)      value = 0;
    md_array(double)      area  = 0;
    md_array(float)       exponent = 0;
    double area_sum = 0.0;
    for (size_t i = 0; i < desc->count; ++i) {
        const double a = desc->area ? (double)desc->area[i] : 1.0;
        const md_float3_t x = desc->xyz[i];
        if (!isfinite(a) || !isfinite(desc->value[i] + x.x + x.y + x.z) || (desc->area && !(a > AREA_EPS * area_max))) continue;
        md_array_push(xyz,      x, heap);
        md_array_push(value,    (double)desc->value[i], heap);
        md_array_push(area,     a, heap);
        md_array_push(exponent, desc->exponent ? desc->exponent[i] : 0.0f, heap);
        area_sum += a;
    }
    const size_t n = md_array_size(xyz);
    if (n == 0) return;

    const double spacing = desc->area ? sqrt(area_sum / (double)n) : nearest_mean(xyz, n);
    // Without areas each stands for a square of that side. How large it is does not matter to a mean, but to how fast values spread
    for (size_t i = 0; !desc->area && spacing > 0.0 && i < n; ++i) area[i] = spacing * spacing;
    diffuse(value, xyz, area, n, spacing, (double)desc->smoothing);
    out->spacing = (float)spacing;

    // As far as the widest of them reaches, which is also how large the cells are: a point is then no more than a cell away
    float reach = 0.0f;
    for (size_t i = 0; i < n; ++i) {
        if (!desc->exponent) exponent[i] = spacing > 0.0 ? (float)(1.0 / (2.0 * spacing * spacing)) : 1.0f;
        if (exponent[i] > 0.0f) reach = MD_MAX(reach, sqrtf(KERNEL_CUT / exponent[i]));
    }
    reach = MD_CLAMP(reach, REACH_MIN, REACH_MAX);

    md_float3_t lo = xyz[0], hi = xyz[0];
    for (size_t i = 1; i < n; ++i) {
        lo = md_float3_min(lo, xyz[i]);
        hi = md_float3_max(hi, xyz[i]);
    }
    const float extent = MD_MAX(hi.x - lo.x, MD_MAX(hi.y - lo.y, hi.z - lo.z));
    out->origin    = lo;
    out->cell_size = MD_MAX(reach, extent / (float)(DIM_MAX - 1));
    for (int k = 0; k < 3; ++k) out->dim[k] = MD_CLAMP((int)floorf((hi.elem[k] - lo.elem[k]) / out->cell_size) + 1, 1, DIM_MAX);

    const size_t cell_count = (size_t)out->dim[0] * out->dim[1] * out->dim[2];
    md_array_resize(out->point,       2 * n, alloc);
    md_array_resize(out->cell_offset, cell_count + 1, alloc);
    md_memset(out->cell_offset, 0, sizeof(uint32_t) * (cell_count + 1));
    int c[3];
    for (size_t i = 0; i < n; ++i) out->cell_offset[cell_at(c, out, xyz[i]) + 1] += 1;
    for (size_t i = 0; i < cell_count; ++i) out->cell_offset[i + 1] += out->cell_offset[i];
    // Backwards, each goes in front of the last one of its cell. Then the offset of a cell is that of the next, one place on
    float* values = md_alloc(heap, sizeof(float) * n);
    for (size_t i = n; i-- > 0;) {
        const uint32_t at = --out->cell_offset[cell_at(c, out, xyz[i]) + 1];
        values[at] = (float)value[i];
        out->point[2 * (size_t)at + 0] = md_float4_from_float3(xyz[i], (float)value[i]);
        out->point[2 * (size_t)at + 1] = md_float4_set((float)area[i], MD_MAX(exponent[i], KERNEL_CUT / (reach * reach)), 0.0f, 0.0f);
    }
    for (size_t i = 0; i < cell_count; ++i) out->cell_offset[i] = out->cell_offset[i + 1];
    out->cell_offset[cell_count] = (uint32_t)n;
    out->count = (uint32_t)n;
    out->span  = md_value_span(values, n);

    md_free(heap, values, sizeof(float) * n);
    md_array_free(xyz,      heap);
    md_array_free(value,    heap);
    md_array_free(area,     heap);
    md_array_free(exponent, heap);
}

void md_point_field_free(md_point_field_t* f) {
    MD_ASSERT(f);
    if (f->alloc) {
        md_array_free(f->point,       f->alloc);
        md_array_free(f->cell_offset, f->alloc);
    }
    *f = (md_point_field_t){.alloc = f->alloc};
}

// As point_value of surface_pass.frag
bool md_point_field_eval(float* out_value, md_float3_t* out_gradient, const md_point_field_t* f, md_float3_t x) {
    MD_ASSERT(f);
    if (out_value)    *out_value    = 0.0f;
    if (out_gradient) *out_gradient = (md_float3_t){0};
    if (f->count == 0) return false;
    int c[3];
    cell_at(c, f, x);
    const int x0 = MD_MAX(c[0] - 1, 0), x1 = MD_MIN(c[0] + 1, f->dim[0] - 1);
    double sum = 0.0, sum_value = 0.0;
    md_float3_t grad = {0}, grad_value = {0};       // Of the two sums
    for (int z = MD_MAX(c[2] - 1, 0); z <= MD_MIN(c[2] + 1, f->dim[2] - 1); ++z) {
        for (int y = MD_MAX(c[1] - 1, 0); y <= MD_MIN(c[1] + 1, f->dim[1] - 1); ++y) {
            const size_t row = ((size_t)z * f->dim[1] + y) * f->dim[0];
            for (uint32_t i = f->cell_offset[row + x0]; i < f->cell_offset[row + x1 + 1]; ++i) {
                const md_float4_t p = f->point[2 * (size_t)i], w = f->point[2 * (size_t)i + 1];
                const md_float3_t d = {x.x - p.x, x.y - p.y, x.z - p.z};
                const float g = w.x * expf(-w.y * md_float3_dot(d, d));
                const md_float3_t dg = md_float3_mul1(d, -2.0f * w.y * g);
                sum        += g;
                sum_value  += g * p.w;
                grad        = md_float3_add(grad, dg);
                grad_value  = md_float3_add(grad_value, md_float3_mul1(dg, p.w));
            }
        }
    }
    if (!(sum > 0.0)) return false;
    const float value = (float)(sum_value / sum);
    if (out_value)    *out_value    = value;
    if (out_gradient) *out_gradient = md_float3_mul1(md_float3_sub(grad_value, md_float3_mul1(grad, value)), (float)(1.0 / sum));
    return true;
}
