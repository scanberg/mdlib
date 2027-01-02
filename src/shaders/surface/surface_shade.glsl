// How surfaces are lit, and the lines on them: what md_gl_surface.c draws, and what a caller draws beside it, a raycaster for
// example, which so gets the same (md_gl_surface_glsl). It goes in front of the shader, after its version.

const float PI     = 3.1415926535;
const float INV_PI = 1.0 / PI;

// The lights and the model. A shader which has them in a block of its own declares them before this, and defines
// SURFACE_UNIFORMS
#if !defined(SURFACE_UNIFORMS)
uniform vec3  u_light_dir;          // toward the key light, view space
uniform vec3  u_dir_radiance;
uniform vec3  u_sky_radiance;
uniform vec3  u_ground_radiance;
uniform float u_roughness;
uniform float u_F0;
uniform float u_basic;
uniform float u_basic_ambient;
uniform float u_basic_specular;
uniform float u_linear_colors;
uniform float u_basic_light;
#endif

// -----------------------------------------------------------------------------
// Shading: the model and lights of the deferred compose pass (md_gl_post.h), so a surface with alpha 1 is lit like the opaque
// geometry around it (with the roughness the caller gives): its color decoded from sRGB to the linear albedo, a key light and
// an environment of sky and ground.
// -----------------------------------------------------------------------------

float FresnelSchlick(float cos_theta, float F0) {
    return F0 + (1.0 - F0) * pow(clamp(1.0 - cos_theta, 0.0, 1.0), 5.0);
}

// The directional albedo of the specular lobe, F0 * x + y: Karis, "Physically Based Shading on Mobile" (2014)
vec2 EnvBRDFApprox(float NdotV, float roughness) {
    const vec4 c0 = vec4(-1.0, -0.0275, -0.572, 0.022);
    const vec4 c1 = vec4( 1.0,  0.0425,  1.04, -0.04);
    vec4  r = roughness * c0 + c1;
    float a004 = min(r.x * r.x, exp2(-9.28 * NdotV)) * r.x + r.y;
    return vec2(-1.04, 1.04) * a004 + r.zw;
}

// The irradiance of the sky and ground hemispheres over pi
vec3 environment_irradiance(vec3 N) {
    return mix(u_ground_radiance, u_sky_radiance, 0.5 + 0.5 * N.y);
}

// Their radiance about the direction R, as seen through a lobe of the roughness
vec3 environment_radiance(vec3 R, float roughness) {
    float w = 0.1 + roughness;
    return mix(u_ground_radiance, u_sky_radiance, smoothstep(-w, w, R.y));
}

// The colors are picked as sRGB
vec3 srgb_to_linear(vec3 c) {
    c = clamp(c, 0.0, 1.0);
    return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), c));
}

float DistributionGGX(float NdotH, float roughness) {
    float a  = roughness * roughness;
    float a2 = a * a;
    float d  = NdotH * NdotH * (a2 - 1.0) + 1.0;
    return a2 / (PI * d * d);
}

float GeometrySchlickGGX(float NdotV, float roughness) {
    float r = roughness + 1.0;
    float k = (r * r) / 8.0;
    return NdotV / (NdotV * (1.0 - k) + k);
}

// The basic model of the compose pass: the color as given where the surface faces the light, darkened toward u_basic_ambient of
// itself away from it, a highlight blended toward white, all on the display (sRGB) values, returned as linear radiance.
const float BASIC_SHININESS = 48.0;

vec3 shade_basic(vec3 color, vec3 N, vec3 V, float highlight) {
    float w = 0.5 + 0.5 * dot(N, u_light_dir);
    vec3  c = clamp(color, 0.0, 1.0) * (u_basic_ambient + u_basic_light * (1.0 - u_basic_ambient) * w * w);
    c /= max(1.0, max(c.r, max(c.g, c.b)));
    vec3  H = normalize(u_light_dir + V);
    float s = u_basic_light * highlight * pow(max(dot(N, H), 0.0), BASIC_SHININESS);
    c = mix(c, vec3(1.0), clamp(s, 0.0, 1.0));
    return (u_linear_colors > 0.5) ? c : srgb_to_linear(c);
}

// The radiance of the medium a surface encloses, where it is dense enough to hide what lies in it: the color of the surface
// where the ray enters it, lit as it is there but for the highlight. The denser the medium, the more the surface looks as if
// it were opaque, and the pattern of a surface colored by a field stays the same.
vec3 medium_radiance(vec3 color, vec3 N, vec3 V) {
    if (u_basic > 0.5) return shade_basic(color, N, V, 0.0);
    vec3 albedo = (u_linear_colors > 0.5) ? clamp(color, 0.0, 1.0) : srgb_to_linear(color);
    vec3 direct = INV_PI * u_dir_radiance * clamp(dot(N, u_light_dir), 0.0, 1.0);
    return albedo * (direct + environment_irradiance(N));
}

// The diffuse part's share of the key light, which keeps a surface from reflecting more than it receives (compose.frag)
float diffuse_share(float roughness) {
    float d = max(0.58 - roughness, 0.0);
    return 1.0 - 0.42 * d * d;
}

// What the surface sends toward the eye (L), and how much it hides of what lies behind it. The diffuse part is scaled by the
// surface's coverage (alpha); the specular part is not, so a clear surface still shows its reflections. The opacity is the
// coverage plus what the surface reflects away. In the basic model the surface is its shaded color over its coverage.
void shade_surface(vec3 color, float alpha, vec3 N, vec3 V, out vec3 L, out float opacity) {
    float a = clamp(alpha, 0.0, 1.0);
    if (u_basic > 0.5) {
        L = a * shade_basic(color, N, V, u_basic_specular);
        opacity = a;
        return;
    }

    float roughness = clamp(u_roughness, 0.04, 1.0);
    float F0 = clamp(u_F0, 0.0, 1.0);
    vec3  albedo = (u_linear_colors > 0.5) ? clamp(color, 0.0, 1.0) : srgb_to_linear(color);

    float NdotV = clamp(dot(N, V), 0.0, 1.0);
    float NdotL = clamp(dot(N, u_light_dir), 0.0, 1.0);

    vec3 diffuse  = vec3(0.0);
    vec3 specular = vec3(0.0);

    if (NdotL > 0.0) {
        vec3  H     = normalize(u_light_dir + V);
        float NdotH = clamp(dot(N, H), 0.0, 1.0);
        float HdotV = clamp(dot(H, V), 0.0, 1.0);
        float D = DistributionGGX(NdotH, roughness);
        float G = GeometrySchlickGGX(NdotV, roughness) * GeometrySchlickGGX(NdotL, roughness);
        float F = FresnelSchlick(HdotV, F0);
        vec3  E = u_dir_radiance;
        specular += vec3(D * G * F / (4.0 * NdotV * NdotL + 0.0001)) * E * NdotL;
        diffuse  += diffuse_share(roughness) * (1.0 - F) * albedo * INV_PI * E * NdotL;
    }

    // What the surface reflects of its surroundings is the directional albedo of its specular lobe:
    // that much of the environment is reflected and that much less passes through
    vec2  ab = EnvBRDFApprox(NdotV, roughness);
    float Fe = F0 * ab.x + ab.y;
    diffuse  += (1.0 - Fe) * albedo * environment_irradiance(N);
    specular += Fe * environment_radiance(reflect(-V, N), roughness);

    L = a * diffuse + specular;
    opacity = 1.0 - (1.0 - a) * (1.0 - Fe);
}

// -----------------------------------------------------------------------------
// Isolines (md_gl_surface.h): lines on the surfaces where a field takes these values, the persistent ones and the transient one,
// u_isoline_width pixels wide.
//
// The field's change per pixel comes from ray differentials (Igehy 1999), not from screen space derivatives: the raycasters find
// a hit inside of a loop, where those are undefined, and the passes of the meshes discard (surface_pass.frag). The rays through the
// next pixel along x and along y meet the tangent plane of the hit, which gives how far the surface point moves per pixel
// (dP/dx, dP/dy), and the field changes by its gradient along that, df/dx = grad f . dP/dx (grad f need not be projected onto
// the tangent plane: dP/dx lies in it). The vertices of a mesh carry the gradient; the raycasters take it from the field volume,
// by central differences over the same offsets as the normals. The distance to the line of value v is then |f - v| / |(df/dx, df/dy)| pixels, and the lines
// keep their width in pixels however the surface is turned.
// -----------------------------------------------------------------------------

#define ISOLINES_MAX 8
uniform int   u_isoline_count;
uniform float u_isoline_values[ISOLINES_MAX];
uniform vec4  u_isoline_colors[ISOLINES_MAX];     // Of alpha 0: dark
uniform int   u_isoline_hover;
uniform float u_isoline_hover_value;
uniform float u_isoline_width;

// Where the ray o + s d meets the plane through P with normal N. At a grazing angle the point runs off far: the
// field changes a lot from one pixel to the next there, which is what it does on the screen.
vec3 isoline_plane_hit(vec3 o, vec3 d, vec3 P, vec3 N) {
    float dn = dot(N, d);
    float lo = 1.0e-6 * length(d);
    dn = (dn < 0.0) ? min(dn, -lo) : max(dn, lo);
    return o + d * (dot(N, P - o) / dn);
}

// The coverage of a line w pixels wide at distance d (pixels) from its middle, box filtered over a pixel
float isoline_coverage(float d, float w) {
    return clamp(0.5 * w + 0.5 - d, 0.0, 1.0);
}

// The isolines painted onto the color of a surface: f the field here, g its change per pixel along the
// surface, so |f - v| / g is the distance in pixels to the line of value v. The persistent lines are dark with a
// light rim and the transient one light with a dark rim, which reads on any color of a map and tells the two
// apart. One with a color of its own has the rim that it stands out from. A line is opaque paint, whatever the coverage of the surface under it.
vec4 apply_isolines(vec4 c, float f, float g) {
    const vec3  DARK  = vec3(0.02);
    const vec3  LIGHT = vec3(0.95);
    const float RIM   = 2.0;            // pixels, both sides together
    float inv_g = 1.0 / max(g, 1.0e-30);
    float w = u_isoline_width;

    float nearest = 1.0e30;
    vec4  own = vec4(0.0);
    for (int i = 0; i < u_isoline_count; ++i) {
        float d = abs(f - u_isoline_values[i]) * inv_g;
        if (d < nearest) {
            nearest = d;
            own = u_isoline_colors[i];
        }
    }
    vec3  line  = own.a > 0.0 ? own.rgb : DARK;
    float cover = isoline_coverage(nearest, w + RIM);
    c.rgb = mix(c.rgb, dot(line, vec3(0.2126, 0.7152, 0.0722)) < 0.35 ? LIGHT : DARK, cover);
    c.rgb = mix(c.rgb, line, isoline_coverage(nearest, w));

    if (u_isoline_hover != 0) {
        float d  = abs(f - u_isoline_hover_value) * inv_g;
        float hc = isoline_coverage(d, w);
        float hr = isoline_coverage(d, w + RIM);
        c.rgb = mix(c.rgb, DARK, hr);
        c.rgb = mix(c.rgb, LIGHT, hc);
        cover = max(cover, hr);
    }
    c.a = mix(c.a, 1.0, cover);
    return c;
}
