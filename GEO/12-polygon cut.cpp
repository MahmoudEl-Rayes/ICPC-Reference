// Clips a convex polygon by directed line A -> B, keeping the LEFT side (orient >= 0). O(N).
vector<pt> polygonCut(const vector<pt> &p, pt a, pt b) {
    vector<pt> res;
    int n = p.size();
    line cutLine(a, b);
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        int s1 = sgn(orient(a, b, p[i]));
        int s2 = sgn(orient(a, b, p[j]));
        if (s1 >= 0) res.push_back(p[i]);
        if (s1 * s2 < 0) {
            pt r;
            inter(cutLine, line(p[i], p[j]), r);
            res.push_back(r);
        }
    }
    return res;
}

// Intersection of two convex CCW polygons p and q. O(|p| * |q|).
vector<pt> convexPolygonIntersect(const vector<pt> &p, const vector<pt> &q) {
    vector<pt> res = q;
    for (int i = 0, n = p.size(); i < n && !res.empty(); i++)
        res = polygonCut(res, p[i], p[(i + 1) % n]);
    return res;
}