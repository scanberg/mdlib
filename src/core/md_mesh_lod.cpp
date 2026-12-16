// md_mesh_lod.h on meshoptimizer's clusterlod.h (ext/meshoptimizer), both C++: the one C++ source of mdlib

#include <core/md_mesh_lod.h>
#include <core/md_allocator.h>
#include <core/md_common.h>
#include <core/md_log.h>

#include <float.h>
#include <math.h>

#include <vector>

#include <meshoptimizer.h>
#define CLUSTERLOD_IMPLEMENTATION
#include <clusterlod.h>

namespace {

struct Build {
    std::vector<uint32_t>          index;
    std::vector<uint32_t>          cluster_offset;
    std::vector<md_mesh_lod_cut_t> cut;
    std::vector<clodBounds>        groups;      // each group's simplified bounds: the fine of the clusters made of it
    uint32_t                       levels = 0;
};

void sphere_of(float out[4], const clodBounds& b) {
    out[0] = b.center[0]; out[1] = b.center[1]; out[2] = b.center[2]; out[3] = b.radius;
}

int take_group(void* user, clodGroup group, const clodCluster* clusters, size_t count) {
    Build& b = *static_cast<Build*>(user);
    const uint32_t id = (uint32_t)b.groups.size();
    for (size_t i = 0; i < count; ++i) {
        const clodCluster& c = clusters[i];
        md_mesh_lod_cut_t cut = {};
        sphere_of(cut.coarse, group.simplified);
        cut.coarse_error = group.simplified.error;
        if (c.refined >= 0) {
            sphere_of(cut.fine, b.groups[c.refined]);
            cut.fine_error = b.groups[c.refined].error;
        } else {
            sphere_of(cut.fine, c.bounds);
        }
        cut.level = (uint32_t)group.depth;
        cut.group = id;
        b.cut.push_back(cut);
        b.index.insert(b.index.end(), c.indices, c.indices + c.index_count);
        b.cluster_offset.push_back((uint32_t)(b.index.size() / 3));
    }
    b.groups.push_back(group.simplified);
    b.levels = MD_MAX(b.levels, (uint32_t)group.depth + 1);
    return (int)id;
}

const float* at(const float* base, size_t stride, size_t i) { return (const float*)((const char*)base + stride * i); }

float error_px(const float sphere[4], float error, const md_mesh_lod_view_t* v) {
    if (v->ortho) return error * v->scale;
    const float x = sphere[0] - v->eye[0], y = sphere[1] - v->eye[1], z = sphere[2] - v->eye[2];
    return error * v->scale / MD_MAX(sqrtf(x * x + y * y + z * z) - sphere[3], v->znear);
}

}

bool md_mesh_lod_build(md_mesh_lod_t* out, const md_mesh_lod_desc_t* desc, md_allocator_i* alloc) {
    MD_ASSERT(out && desc && alloc);
    md_memset(out, 0, sizeof(*out));
    const size_t nv = desc->vertex_count, ni = desc->index_count - desc->index_count % 3;
    if (!desc->position || !desc->index || !ni) {
        MD_LOG_ERROR("md_mesh_lod_build: a mesh without triangles");
        return false;
    }
    for (size_t i = 0; i < ni; ++i) {
        if (desc->index[i] >= nv) {
            MD_LOG_ERROR("md_mesh_lod_build: index %u past the %u vertices", desc->index[i], desc->vertex_count);
            return false;
        }
    }

    // The attributes side by side: the normal, then the value over its range
    const size_t pos_stride = desc->position_stride ? desc->position_stride : 12;
    const size_t nrm_stride = desc->normal_stride   ? desc->normal_stride   : 12;
    const size_t val_stride = desc->value_stride    ? desc->value_stride    : 4;
    const size_t na = (desc->normal ? 3 : 0) + (desc->value ? 1 : 0);
    float weight[4] = {};
    size_t k = 0;
    if (desc->normal) for (; k < 3; ++k) weight[k] = desc->normal_weight > 0.0f ? desc->normal_weight : 0.5f;
    if (desc->value) weight[k] = desc->value_weight > 0.0f ? desc->value_weight : 2.0f;

    std::vector<float> attr(nv * na);
    if (desc->normal) {
        for (size_t i = 0; i < nv; ++i) md_memcpy(&attr[i * na], at(desc->normal, nrm_stride, i), 3 * sizeof(float));
    }
    if (desc->value) {
        float lo = desc->value_beg, hi = desc->value_end;
        if (lo == 0.0f && hi == 0.0f) {
            lo = FLT_MAX; hi = -FLT_MAX;
            for (size_t i = 0; i < nv; ++i) {
                const float v = *at(desc->value, val_stride, i);
                if (isfinite(v)) { lo = MD_MIN(lo, v); hi = MD_MAX(hi, v); }
            }
        }
        if (lo > hi) { const float t = lo; lo = hi; hi = t; }
        const float inv = hi > lo ? 1.0f / (hi - lo) : 0.0f;
        // Held to the range, as a colour map does: past its ends there is nothing to keep
        for (size_t i = 0; i < nv; ++i) {
            const float v = *at(desc->value, val_stride, i);
            attr[i * na + na - 1] = isfinite(v) ? MD_CLAMP((v - lo) * inv, 0.0f, 1.0f) : 0.0f;
        }
    }

    clodConfig config = clodDefaultConfig(MD_MESH_LOD_CLUSTER);
    // The attributes' error as it is, not held to the scale of the positions' (on smooth surfaces the same)
    config.simplify_error_clamped = false;
    // Never by merging the vertices of a grid's cells, whatever they are connected to: a surface stays closed
    config.simplify_fallback_sloppy = false;
    config.optimize_bounds = true;

    clodMesh mesh = {};
    mesh.indices = desc->index;
    mesh.index_count = ni;
    mesh.vertex_count = nv;
    mesh.vertex_positions = desc->position;
    mesh.vertex_positions_stride = pos_stride;
    mesh.vertex_attributes = na ? attr.data() : nullptr;
    mesh.vertex_attributes_stride = na * sizeof(float);
    mesh.attribute_weights = na ? weight : nullptr;
    mesh.attribute_count = na;

    Build b;
    b.index.reserve(2 * ni + ni / 8);
    b.cluster_offset.push_back(0);
    clodBuild(config, mesh, &b, take_group);

    const size_t nc = b.cut.size();
    out->alloc          = alloc;
    out->index          = (uint32_t*)md_alloc(alloc, b.index.size() * sizeof(uint32_t));
    out->cluster_offset = (uint32_t*)md_alloc(alloc, (nc + 1) * sizeof(uint32_t));
    out->cut            = (md_mesh_lod_cut_t*)md_alloc(alloc, nc * sizeof(md_mesh_lod_cut_t));
    if (!out->index || !out->cluster_offset || !out->cut) {
        MD_LOG_ERROR("md_mesh_lod_build: out of memory (%zu triangles)", b.index.size() / 3);
        if (out->index)          md_free(alloc, out->index, b.index.size() * sizeof(uint32_t));
        if (out->cluster_offset) md_free(alloc, out->cluster_offset, (nc + 1) * sizeof(uint32_t));
        if (out->cut)            md_free(alloc, out->cut, nc * sizeof(md_mesh_lod_cut_t));
        md_memset(out, 0, sizeof(*out));
        return false;
    }
    out->triangle_count = (uint32_t)(b.index.size() / 3);
    out->cluster_count  = (uint32_t)nc;
    out->level_count    = b.levels;
    out->group_count    = (uint32_t)b.groups.size();
    md_memcpy(out->index, b.index.data(), b.index.size() * sizeof(uint32_t));
    md_memcpy(out->cluster_offset, b.cluster_offset.data(), (nc + 1) * sizeof(uint32_t));
    md_memcpy(out->cut, b.cut.data(), nc * sizeof(md_mesh_lod_cut_t));
    return true;
}

void md_mesh_lod_free(md_mesh_lod_t* lod) {
    if (!lod || !lod->alloc) return;
    md_free(lod->alloc, lod->index, (size_t)lod->triangle_count * 3 * sizeof(uint32_t));
    md_free(lod->alloc, lod->cluster_offset, ((size_t)lod->cluster_count + 1) * sizeof(uint32_t));
    md_free(lod->alloc, lod->cut, (size_t)lod->cluster_count * sizeof(md_mesh_lod_cut_t));
    md_memset(lod, 0, sizeof(*lod));
}

bool md_mesh_lod_in_cut(const md_mesh_lod_cut_t* cut, const md_mesh_lod_view_t* view, float max_px) {
    return error_px(cut->fine, cut->fine_error, view) <= max_px && error_px(cut->coarse, cut->coarse_error, view) > max_px;
}
