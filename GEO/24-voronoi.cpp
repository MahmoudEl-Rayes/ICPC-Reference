// Bounded Voronoi Diagram for a set of points.
// res[i] = Voronoi cell of pnts[i] clipped to bounding_poly (must be convex & CCW).
// Complexity: O(N^3) worst-case (O(N^2) typical). Safe for N <= 500.
// Requires polygonCut() from 12-polygon_cut.
vector<vector<pt>> voronoi(const vector<pt> &pnts, const vector<pt> &bounding_poly) {
    int n = pnts.size();
    vector<vector<pt>> res(n);
    for (int i = 0; i < n; i++) {
        res[i] = bounding_poly;
        for (int j = 0; j < n && !res[i].empty(); j++) {
            if (i == j) continue;
            pt v = pnts[j] - pnts[i];
            if (abs(v) <= EPS) continue;
            pt m = (pnts[i] + pnts[j]) / (T)2.0;
            res[i] = polygonCut(res[i], m, m + perp(v));
        }
    }
    return res;
}