// Unsigned area of triangle ABC
T areaTriangle(pt a, pt b, pt c) {
    return abs(cross(b - a, c - a)) / (T)2.0;
}

// Unsigned area of any simple polygon (vertices in CW or CCW order)
T areaPolygon(const vector<pt> &p) {
    T area = 0.0;
    for (int i = 0, n = p.size(); i < n; i++)
        area += cross(p[i], p[(i + 1) % n]);
    return abs(area) / (T)2.0;
}

// Ray casting helpers (keep exact >= here to avoid double-counting vertices)
bool above(pt a, pt p) { return p.y >= a.y; }
bool crossesRay(pt a, pt p, pt q) {
    return (above(a, q) - above(a, p)) * orient(a, p, q) > 0;
}

// Point in simple polygon in O(N). strict=true: boundary counts as OUTSIDE.
bool inPolygon(const vector<pt> &p, pt a, bool strict = true) {
    int numCrossings = 0, n = p.size();
    for (int i = 0; i < n; i++) {
        if (onSegment(p[i], p[(i + 1) % n], a)) return !strict;
        numCrossings += crossesRay(a, p[i], p[(i + 1) % n]);
    }
    return numCrossings & 1;
}
// True if simple polygon (no duplicate consecutive vertices) is convex.
// True if simple polygon is convex (allows collinear points on edges; false if all collinear)
bool isConvex(const vector<pt> &p) {
    int n = p.size();
    if (n < 3) return false;
    bool pos = false, neg = false;
    for (int i = 0; i < n; i++) {
        T cp = orient(p[i], p[(i + 1) % n], p[(i + 2) % n]);
        pos |= (cp > EPS);
        neg |= (cp < -EPS);
    }
    return pos ^ neg;
}

/* Pick's Theorem (integer vertices only):
   Area = I + B/2 - 1  =>  2*Area = 2*I + B - 2
   I = interior lattice points, B = boundary lattice points */
long long latticeAB(pt A, pt B) {
    long long dx = llroundl(fabsl(A.x - B.x));
    long long dy = llroundl(fabsl(A.y - B.y));
    
    return gcd(dx, dy) + 1;
}

// Total lattice points on the boundary of an integer-vertex polygon
long long calcBoundary(const vector<pt> &p) {
    int n = p.size();
    long long ans = 0;
    for (int i = 0; i < n; ++i)
        ans += latticeAB(p[i], p[(i + 1) % n]);
    return ans - n;
}

// Centroid (center of mass) of a simple polygon (CW or CCW)
pt polygonCentroid(const vector<pt> &p) {
    pt res = {0, 0};
    T A = 0;
    for (int i = 0, n = p.size(); i < n; i++) {
        int j = (i + 1) % n;
        T c = cross(p[i], p[j]);
        res = res + (p[i] + p[j]) * c;
        A += c;
    }
    A /= (T)2.0;
    if (abs(A) <= EPS) return {0, 0};
    return res / ((T)6.0 * A);
}