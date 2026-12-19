
// for intger points
// 0: origin (0, 0) | 1: [0, PI) | 2: [PI, 2*PI)
// Uses exact 0 (no EPS) to guarantee strict weak ordering in std::sort.
int half(pt p) {
    if (p.x == 0 && p.y == 0) return 0;
    return (p.y > 0 || (p.y == 0 && p.x > 0)) ? 1 : 2;
}
// CCW around origin starting from +x axis (origin first, ties by distance).
// Around pivot O: sort(all(v), [&](pt a, pt b) { return polarCmp(a - O, b - O); });
bool polarCmp(pt a, pt b) {
    int ha = half(a), hb = half(b);
    if (ha != hb) return ha < hb;
    T cr = cross(a, b);
    if (cr != 0) return cr > 0;
    return sq(a) < sq(b);
}