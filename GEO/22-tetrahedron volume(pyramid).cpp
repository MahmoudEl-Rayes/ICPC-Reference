// Volume of a tetrahedron ABCD from its 6 edge lengths (Heron-type formula).
// Parameter order: 3 edges meeting at A (ab, ac, ad), then their opposite edges (bc, bd, cd).
T tetrahedronVolume(T ab, T ac, T ad, T bc, T bd, T cd) {
    T w = ab, v = ac, u = ad, U = bc, V = bd, W = cd;
    if (sgn(u) <= 0 || sgn(v) <= 0 || sgn(w) <= 0) return 0;

    T A = (w - U + v) * (U + v + w), X = (U - v + w) * (v - w + U);
    T B = (u - V + w) * (V + w + u), Y = (V - w + u) * (w - u + V);
    T C = (v - W + u) * (W + u + v), Z = (W - u + v) * (u - v + W);

    T a = sqrt(max((T)0.0, X * B * C));
    T b = sqrt(max((T)0.0, A * Y * C));
    T c = sqrt(max((T)0.0, A * B * Z));
    T d = sqrt(max((T)0.0, X * Y * Z));

    T vol = (-a + b + c + d) * (a - b + c + d) * (a + b - c + d) * (a + b + c - d);
    return sqrt(max((T)0.0, vol)) / ((T)192.0 * u * v * w);
}