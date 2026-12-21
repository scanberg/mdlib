#include "bench_qm.h"

#include <core/md_allocator.h>
#include <core/md_arena_allocator.h>
#include <core/md_grid.h>
#include <core/md_unit.h>
#include <core/md_vec_math.h>
#include <md_qm.h>

#include <float.h>
#include <math.h>

#define ANGSTROM_TO_BOHR 1.8897261246257702

bool bench_qm_load(bench_t* b, bench_qm_t* q, const bench_file_t* f) {
    md_memset(q, 0, sizeof(*q));
    q->arena = md_arena_allocator_create(md_get_heap_allocator(), MD_MEGABYTES(64));
    q->sys   = (md_system_t){ .alloc = q->arena };
    q->state = (md_system_state_t){ .alloc = q->arena };
    const char* lacks = NULL;
    if (!bench_load_system(&q->sys, &q->state, f->path, NULL)) {
        lacks = "could not be loaded";
    } else if (!md_gto_basis_extract_attributes(&q->basis, &q->sys.attributes, q->arena)) {
        lacks = "has no basis";
    } else {
        q->num_ao = md_gto_basis_num_ao(&q->basis);
        const md_attribute_t* c = md_attributes_find(&q->sys.attributes, MD_STR_LIT("qm/atom/coordinate"));     // Angstrom
        const size_t num_values = c ? md_attribute_element_count(&c->format) : 0;
        q->num_atoms = num_values / 3;
        double* xyz = md_alloc(q->arena, sizeof(double) * MD_MAX(num_values, 1));
        if (!c || q->num_atoms < md_gto_basis_num_atoms(&q->basis) ||
            md_attribute_extract_f64(xyz, num_values, &q->sys.attributes, c, md_attribute_slice_all(), md_unit_none()) != num_values) {
            lacks = "has no coordinates for the atoms of its basis";
        } else {
            q->xyz = md_alloc(q->arena, sizeof(float) * num_values);
            for (int k = 0; k < 3; ++k) { q->lo[k] = FLT_MAX; q->hi[k] = -FLT_MAX; }
            for (size_t i = 0; i < num_values; ++i) {
                q->xyz[i] = (float)(xyz[i] * ANGSTROM_TO_BOHR);
                q->lo[i % 3] = MD_MIN(q->lo[i % 3], q->xyz[i]);
                q->hi[i % 3] = MD_MAX(q->hi[i % 3], q->xyz[i]);
            }
        }
    }
    if (!lacks) {
        const md_str_t total = MD_STR_LIT("orbital/total/density"), alpha = MD_STR_LIT("orbital/alpha/density");
        size_t num_ao = 0;
        q->num_occ = md_qm_density_orbitals(&q->rows, &q->weight, &num_ao, &q->sys,
                                            md_qm_density_factors_available(&q->sys, total) ? total : alpha, q->arena);
        if (!q->num_occ || num_ao != q->num_ao) lacks = "has no orbitals of a density over its basis";
    }
    if (lacks) {
        bench_error(b, "%s: %s", f->name, lacks);
        bench_qm_free(q);
        return false;
    }
    return true;
}

void bench_qm_free(bench_qm_t* q) {
    if (q->arena) md_arena_allocator_destroy(q->arena);
    md_memset(q, 0, sizeof(*q));
}

md_grid_t bench_qm_grid(const bench_qm_t* q, double h, double margin) {
    float lo[3], hi[3];
    for (int k = 0; k < 3; ++k) {
        lo[k] = q->lo[k] - (float)margin;
        hi[k] = q->hi[k] + (float)margin;
    }
    return (md_grid_t){
        .orientation = md_float3x3_ident(),
        .origin  = md_float3_set(lo[0], lo[1], lo[2]),
        .spacing = md_float3_set1((float)h),
        .dim     = { (int)ceil((hi[0] - lo[0]) / h), (int)ceil((hi[1] - lo[1]) / h), (int)ceil((hi[2] - lo[2]) / h) },
    };
}
