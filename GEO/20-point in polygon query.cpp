// O(log N) point-in-convex-polygon query.
// Input polygon MUST be convex and in CCW order (no duplicate points).
struct ConvexPolygonQueries {
    vector<pt> p;
    int n;

    ConvexPolygonQueries(vector<pt> pts) : n(pts.size()) {
        if (n == 0) return;
        int pos = 0;
        for (int i = 1; i < n; i++) {
            if (dcmp(pts[i].x, pts[pos].x) < 0 ||
               (dcmp(pts[i].x, pts[pos].x) == 0 && dcmp(pts[i].y, pts[pos].y) < 0)) {
                pos = i;
            }
        }
        rotate(pts.begin(), pts.begin() + pos, pts.end());
        p = move(pts);
    }

    // strict=false: inside or on boundary | strict=true: strictly inside
    bool contains(pt q, bool strict = false) const {
        if (n < 3) {
            if (strict || n == 0) return false;
            if (n == 1) return sgn(abs(p[0] - q)) == 0;
            return onSegment(p[0], p[1], q);
        }

        pt vq = q - p[0], v1 = p[1] - p[0], vn = p[n - 1] - p[0];
        int c1 = sgn(cross(v1, vq)), cn = sgn(cross(vn, vq));
        if (c1 < 0 || cn > 0) return false;
        if (c1 == 0) return !strict && onSegment(p[0], p[1], q);
        if (cn == 0) return !strict && onSegment(p[0], p[n - 1], q);

        int l = 1, r = n - 2, idx = 1;
        while (l <= r) {
            int mid = l + (r - l) / 2;
            if (sgn(cross(p[mid] - p[0], vq)) >= 0) {
                idx = mid;
                l = mid + 1;
            } else {
                r = mid - 1;
            }
        }
        int side = sgn(orient(p[idx], p[idx + 1], q));
        return strict ? side > 0 : side >= 0;
    }
};