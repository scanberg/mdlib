// The bounds along one axis of the image plane z = -1 of the part of a sphere behind the near plane, (min, max): a is the
// center along that axis, z its depth coordinate (Mara and McGuire, "2D Polyhedral Bounds of a Clipped, Perspective-Projected
// 3D Sphere", 2013). In the plane of the axis and the view direction the sphere is a circle, and a bound is where a line
// through the eye touches it, or where the near plane cuts it if that point is in front of the near plane.
vec2 sphere_bounds(float a, float z, float r, float near_plane) {
    float cut = sqrt(max(r * r - (near_plane + z) * (near_plane + z), 0.0));
    vec2  s   = (a + vec2(-cut, cut)) / near_plane;
    float c2  = a * a + z * z;
    if (c2 > r * r) {
        float t = sqrt(c2 - r * r);
        vec2  p = t * a + vec2(r, -r) * z;
        vec2  q = vec2(r, -r) * a - t * z;
        if (q.x * t > near_plane * c2) s.x = p.x / q.x;
        if (q.y * t > near_plane * c2) s.y = p.y / q.y;
    }
    return s;
}
