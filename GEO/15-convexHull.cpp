// Exact lexicographical sort (by X, then Y). Safe for std::sort (strict weak ordering).
bool lexComp(const pt &a, const pt &b) {
    return a.x != b.x ? a.x < b.x : a.y < b.y;
}

// Andrew's Monotone Chain: strictly convex hull in CCW order. O(N log N).
// Note: to KEEP collinear boundary points, change <= EPS to < -EPS
// (and handle the all-collinear case separately so interior points aren't duplicated).
vector<pt> convexHull(vector<pt> pnts) {
    sort(pnts.begin(), pnts.end(), lexComp);
    pnts.erase(unique(pnts.begin(), pnts.end(), [](pt a, pt b) {
        return abs(a - b) <= EPS;
    }), pnts.end());

    int n = pnts.size(), k = 0;
    if (n <= 2) return pnts;

    vector<pt> hull(2 * n);
    // Lower hull
    for (int i = 0; i < n; ++i) {
        while (k >= 2 && orient(hull[k - 2], hull[k - 1], pnts[i]) <= EPS) k--;
        hull[k++] = pnts[i];
    }
    // Upper hull
    for (int i = n - 2, t = k + 1; i >= 0; --i) {
        while (k >= t && orient(hull[k - 2], hull[k - 1], pnts[i]) <= EPS) k--;
        hull[k++] = pnts[i];
    }
    hull.resize(k - 1);
    return hull;
}