// SOLVENT EXCLUDED SURFACE. What its saddles and probes are drawn from (md_gl_ses_t), in front of the vertex shaders of both.
// The third part of it, the convex patches, are the spheres of the atoms: whole ones, as what is not of the surface is
// behind the rest of it.
//
// Everything is worked out in view space from the atoms and the probes, so that the patches which meet at an edge have it from
// the same points. The order around a patch turns with a mirrored copy (instance_mirrored).

uniform usamplerBuffer u_index;         // SADDLES, RGBA32UI: the atoms, the probes at the ends (NONE: a whole circle)
uniform usamplerBuffer u_ses_probes;    // RGBA32UI, two per probe: its position and where its near probes start, its atoms and
                                        // how many near probes it has

vec3 ses_probe(uint i) { return view_point(uintBitsToFloat(texelFetch(u_ses_probes, int(2u * i)).xyz)); }

// -1 for a copy which is a mirror image, else 1
float instance_mirrored() {
    return dot(cross(instance_row[0].xyz, instance_row[1].xyz), instance_row[2].xyz) < 0.0 ? -1.0 : 1.0;
}

// Whether a patch faces away from the eye all over. It is on a tube or a probe with the center c in reach r of it, in directions
// d from there within a cone about m (c_a, the cosine of its half angle), and is seen from the side of the center: where
// d.(c + r d) > 0. Half of the patches do not, and need no quad.
bool faces_away(vec3 m, float c_a, vec3 c, float r) {
#if ORTHO
    c = vec3(0.0, 0.0, -1.0);
    r = 0.0;
#endif
    if (c_a <= 0.0) return false;
    float along = dot(m, c);
    float l     = length(c);
    if (along >= l * c_a) return false;     // The ray through the center is in the cone
    float most = along * c_a + sqrt(max((l - along) * (l + along), 0.0) * (1.0 - c_a * c_a));
    return most + r < -1.0e-3 * max(l, 1.0);
}

// A corner of a quad in front of the box about c with the half axes e, bounding its image, as the point of it in view space.
// False if all of the box is in front of the near plane. The quad is along the axis whose image makes it the smallest.
bool box_corner(vec3 c, vec3 e[3], out vec3 view_pos) {
    float ez = abs(e[0].z) + abs(e[1].z) + abs(e[2].z);
    if (c.z - ez >= -u_near) return false;
    float z = min(c.z + ez, -u_near);

    uint corner = uint(gl_VertexID) & 3u;
    vec2 at = vec2((corner & 1u) != 0u ? 1.0 : 0.0, (corner & 2u) != 0u ? 1.0 : 0.0);

#if !ORTHO
    if (c.z + ez > -u_near) {
        // It reaches in front of the near plane, or behind the eye
        vec3 h = abs(e[0]) + abs(e[1]) + abs(e[2]);
        vec2 x = box_support(c - h, c + h, vec2(1.0, 0.0));
        vec2 y = box_support(c - h, c + h, vec2(0.0, 1.0));
        view_pos = unproject(vec2(mix(x.x, x.y, at.x), mix(y.x, y.y, at.y)), z);
        return true;
    }
#endif

    vec2 p[8];
    for (int i = 0; i < 8; ++i) {
        p[i] = image(c + ((i & 1) != 0 ? e[0] : -e[0]) + ((i & 2) != 0 ? e[1] : -e[1]) + ((i & 4) != 0 ? e[2] : -e[2]));
    }
    float best = 1.0e38;
    vec2  corner_at = vec2(0.0);
    for (int k = 0; k < 3; ++k) {
        vec2  g = p[1 << k] - p[0];
        float l = length(g);
        g = l > 1.0e-12 ? g / l : vec2(1.0, 0.0);
        vec2 gp = vec2(-g.y, g.x);
        vec2 lo = vec2(1.0e38), hi = vec2(-1.0e38);
        for (int i = 0; i < 8; ++i) {
            vec2 q = vec2(dot(p[i], g), dot(p[i], gp));
            lo = min(lo, q);
            hi = max(hi, q);
        }
        vec2 size = hi - lo;
        if (size.x * size.y < best) {
            best = size.x * size.y;
            vec2 q = mix(lo - MARGIN, hi + MARGIN, at);
            corner_at = q.x * g + q.y * gp;
        }
    }
    view_pos = unproject(corner_at, z);
    return true;
}

// The patches are cut a little outside of their edges (SES_SLACK of the fragment shaders), and the boxes hold that
#define BOX_SLACK 1.0e-3
