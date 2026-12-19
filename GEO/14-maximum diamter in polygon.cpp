// O(N) - Maximum squared distance between any two vertices of a CCW convex polygon.
// Call convexHull() first (CCW order, no duplicate points).
T maxDist2(const vector<pt> &poly) {
    int n = poly.size();
    if (n < 2) return 0;
    T res = 0;
    for (int i = 0, j = 1; i < n; ++i) {
        pt ei = poly[(i + 1) % n] - poly[i];
        while (cross(ei, poly[(j + 1) % n] - poly[j]) > EPS) {
            j = (j + 1) % n;
        }
        res = max(res, sq(poly[i] - poly[j]));
        res = max(res, sq(poly[(i + 1) % n] - poly[j]));
    }
    return res;
}