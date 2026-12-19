struct line {
    // ax + by = c  <=>  cross(v, p) = c, where v = (b, -a) is direction vector
    pt v;
    T c;

    line() = default;
    line(pt v, T c) : v(v), c(c) {}
    // From ax + by = c (if given ax + by + c = 0, pass -c)
    line(T a, T b, T _c) : v(b, -a), c(_c) {}
    // Directed line p -> q (requires p != q)
    line(pt p, pt q) {
        v = q - p;
        c = cross(v, p);
    }

    // > 0: left (CCW), < 0: right (CW), 0: on line (unnormalized; scales with |v|)
    T side(pt p) { return cross(v, p) - c; }
    // Smallest distance from p to line (use sgn(dist(p)) == 0 to test on-line)
    T dist(pt p) { return fabsl(side(p)) / abs(v); }
    T sqDist(pt p) { return side(p) * side(p) / sq(v); }
    // Line perpendicular to this one through p (direction = perp(v))
    line perpThrough(pt p) { return {perp(v), -dot(v, p)}; }
    // 1D sort along line direction: [&](pt a, pt b){ return l.cmpProj(a, b); }
    bool cmpProj(pt p, pt q) { return dot(v, p) < dot(v, q); }
    // Translate line by vector t
    line translate(pt t) { return {v, c + cross(v, t)}; }
    // Shift line parallel to the left (CCW) by dist
    line shiftLeft(T dist) { return {v, c + dist * abs(v)}; }
    // Closest point on line to p (orthogonal projection)
    pt proj(pt p) { return p - perp(v) * side(p) / sq(v); }
    // Reflection of p across line
    pt refl(pt p) { return p - perp(v) * (T)2.0 * side(p) / sq(v); }
};

// Intersection of two infinite lines. Returns false if parallel or coincident.
bool inter(line l1, line l2, pt &out) {
    T d = cross(l1.v, l2.v);
    if (fabsl(d) <= 1e-12L * abs(l1.v) * abs(l2.v)) return false;
    out = (l2.v * l1.c - l1.v * l2.c) / d;
    return true;
}

// Bisector of l1 and l2.
// interior=1: bisects angle between directions l1.v & l2.v (v2_hat + v1_hat).
// interior=0: perpendicular bisector (v2_hat - v1_hat).
// WARNING: for consecutive CCW polygon edges (AB, BC), use interior=0 (or orient rays from B).
line bisector(line l1, line l2, bool interior) {
    T n1 = abs(l1.v), n2 = abs(l2.v);
    assert(fabsl(cross(l1.v, l2.v)) > 1e-12L * n1 * n2);
    T sign = interior ? 1 : -1;
    return {
        l2.v / n2 + l1.v / n1 * sign,
        l2.c / n2 + l1.c / n1 * sign
    };
}