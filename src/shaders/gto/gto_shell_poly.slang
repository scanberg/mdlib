// gto_shell_poly.slang
//
// The angular part of a shell of an orbital contracted with the orbital's coefficients: one homogeneous polynomial of
// degree l, P(d) = sum_c C[c] x^i y^j z^k, evaluated with its gradient instead of the shell's (l + 1)(l + 2) / 2
// components one by one. By Euler's theorem P = d . grad P / l, so the gradient gives the value.
//
// The coefficients carry the components' normalizations, and are in the order documented in md_gto.h.

#ifndef GTO_SHELL_POLY_SLANG
#define GTO_SHELL_POLY_SLANG

// Where a shell's coefficients are: only those of its l are read
interface IGtoShellCoeffs {
    float at(uint c);
}

// P and its gradient G at V points, d from the shell's centre; l at most 4 (MD_GTO_MAX_ANGULAR_MOMENTUM)
void gto_shell_poly<T : IGtoShellCoeffs, let V : int>(uint l, T C, float3 d[V], out float P[V], out float3 G[V]) {
    switch (l) {
    case 0u: {
        const float c = C.at(0u);
        [ForceUnroll] for (int v = 0; v < V; ++v) { G[v] = float3(0.0f); P[v] = c; }
    } break;
    case 1u: {
        const float3 c = float3(C.at(0u), C.at(1u), C.at(2u));
        [ForceUnroll] for (int v = 0; v < V; ++v) { G[v] = c; P[v] = dot(c, d[v]); }
    } break;
    case 2u: {
        const float xx = C.at(0u), xy = C.at(1u), xz = C.at(2u), yy = C.at(3u), yz = C.at(4u), zz = C.at(5u);
        [ForceUnroll] for (int v = 0; v < V; ++v) {
            const float3 q = d[v];
            G[v] = float3(2.0f * xx, xy, xz) * q.x + float3(xy, 2.0f * yy, yz) * q.y + float3(xz, yz, 2.0f * zz) * q.z;
            P[v] = 0.5f * dot(G[v], q);
        }
    } break;
    case 3u: {
        const float xxx = C.at(0u), xxy = C.at(1u), xxz = C.at(2u), xyy = C.at(3u), xyz = C.at(4u), xzz = C.at(5u);
        const float yyy = C.at(6u), yyz = C.at(7u), yzz = C.at(8u), zzz = C.at(9u);
        [ForceUnroll] for (int v = 0; v < V; ++v) {
            const float3 q = d[v];
            const float3 s = q * q;
            const float3 t = q.xxy * q.yzz;     // xy, xz, yz
            G[v] = float3(3.0f * xxx, xxy, xxz) * s.x + float3(xyy, 3.0f * yyy, yyz) * s.y + float3(xzz, yzz, 3.0f * zzz) * s.z
                 + float3(2.0f * xxy, 2.0f * xyy, xyz) * t.x + float3(2.0f * xxz, xyz, 2.0f * xzz) * t.y
                 + float3(xyz, 2.0f * yyz, 2.0f * yzz) * t.z;
            P[v] = dot(G[v], q) * (1.0f / 3.0f);
        }
    } break;
    default: {
        const float xxxx = C.at(0u), xxxy = C.at(1u), xxxz = C.at(2u), xxyy = C.at(3u), xxyz = C.at(4u), xxzz = C.at(5u);
        const float xyyy = C.at(6u), xyyz = C.at(7u), xyzz = C.at(8u), xzzz = C.at(9u);
        const float yyyy = C.at(10u), yyyz = C.at(11u), yyzz = C.at(12u), yzzz = C.at(13u), zzzz = C.at(14u);
        [ForceUnroll] for (int v = 0; v < V; ++v) {
            const float3 q = d[v];
            const float3 s = q * q;
            G[v] = float3(4.0f * xxxx, xxxy, xxxz)               * (s.x * q.x)
                 + float3(3.0f * xxxy, 2.0f * xxyy, xxyz)        * (s.x * q.y)
                 + float3(3.0f * xxxz, xxyz, 2.0f * xxzz)        * (s.x * q.z)
                 + float3(2.0f * xxyy, 3.0f * xyyy, xyyz)        * (s.y * q.x)
                 + float3(2.0f * xxyz, 2.0f * xyyz, 2.0f * xyzz) * (q.x * q.y * q.z)
                 + float3(2.0f * xxzz, xyzz, 3.0f * xzzz)        * (s.z * q.x)
                 + float3(xyyy, 4.0f * yyyy, yyyz)               * (s.y * q.y)
                 + float3(xyyz, 3.0f * yyyz, 2.0f * yyzz)        * (s.y * q.z)
                 + float3(xyzz, 2.0f * yyzz, 3.0f * yzzz)        * (s.z * q.y)
                 + float3(xzzz, yzzz, 4.0f * zzzz)               * (s.z * q.z);
            P[v] = dot(G[v], q) * 0.25f;
        }
    } break;
    }
}

// P alone, for about half of that
void gto_shell_poly_value<T : IGtoShellCoeffs, let V : int>(uint l, T C, float3 d[V], out float P[V]) {
    switch (l) {
    case 0u: {
        const float c = C.at(0u);
        [ForceUnroll] for (int v = 0; v < V; ++v) P[v] = c;
    } break;
    case 1u: {
        const float3 c = float3(C.at(0u), C.at(1u), C.at(2u));
        [ForceUnroll] for (int v = 0; v < V; ++v) P[v] = dot(c, d[v]);
    } break;
    case 2u: {
        const float xx = C.at(0u), xy = C.at(1u), xz = C.at(2u), yy = C.at(3u), yz = C.at(4u), zz = C.at(5u);
        [ForceUnroll] for (int v = 0; v < V; ++v) {
            const float x = d[v].x, y = d[v].y, z = d[v].z;
            P[v] = x * (xx * x + xy * y + xz * z) + y * (yy * y + yz * z) + zz * z * z;
        }
    } break;
    case 3u: {
        const float xxx = C.at(0u), xxy = C.at(1u), xxz = C.at(2u), xyy = C.at(3u), xyz = C.at(4u), xzz = C.at(5u);
        const float yyy = C.at(6u), yyz = C.at(7u), yzz = C.at(8u), zzz = C.at(9u);
        [ForceUnroll] for (int v = 0; v < V; ++v) {
            const float x = d[v].x, y = d[v].y, z = d[v].z, z2 = z * z;
            P[v] = x * (x * (xxx * x + xxy * y + xxz * z) + y * (xyy * y + xyz * z) + xzz * z2)
                 + y * (y * (yyy * y + yyz * z) + yzz * z2) + zzz * z2 * z;
        }
    } break;
    default: {
        const float xxxx = C.at(0u), xxxy = C.at(1u), xxxz = C.at(2u), xxyy = C.at(3u), xxyz = C.at(4u), xxzz = C.at(5u);
        const float xyyy = C.at(6u), xyyz = C.at(7u), xyzz = C.at(8u), xzzz = C.at(9u);
        const float yyyy = C.at(10u), yyyz = C.at(11u), yyzz = C.at(12u), yzzz = C.at(13u), zzzz = C.at(14u);
        [ForceUnroll] for (int v = 0; v < V; ++v) {
            const float x = d[v].x, y = d[v].y, z = d[v].z, z2 = z * z, z3 = z2 * z;
            P[v] = x * (x * (x * (xxxx * x + xxxy * y + xxxz * z) + y * (xxyy * y + xxyz * z) + xxzz * z2)
                        + y * (y * (xyyy * y + xyyz * z) + xyzz * z2) + xzzz * z3)
                 + y * (y * (y * (yyyy * y + yyyz * z) + yyzz * z2) + yzzz * z3) + zzzz * z3 * z;
        }
    } break;
    }
}

#endif
