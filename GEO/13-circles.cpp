// Returns {center, radius} of circle through non-collinear points A, B, C
pair<pt, T> circumCircle(pt a, pt b, pt c) {
    b = b - a, c = c - a;
    assert(sgn(cross(b, c)) != 0);
    pt v = perp(b * sq(c) - c * sq(b)) / cross(b, c) / (T)2.0;
    return {a + v, abs(v)};
}

// Circle (o, r) and line l intersection. Returns count (0, 1, 2); populates out.
int circleLine(pt o, T r, line l, pair<pt, pt> &out) {
    T h2 = r * r - l.sqDist(o);
    if (sgn(h2) >= 0) {
        pt p = l.proj(o);
        pt h = l.v * (sqrt(max((T)0.0, h2)) / abs(l.v));
        out = {p - h, p + h};
    }
    return 1 + sgn(h2);
}

// Intersection of circles (o1, r1) and (o2, r2). Returns count (0, 1, 2); populates out.
// Asserts circles are not identical.
int circleCircle(pt o1, T r1, pt o2, T r2, pair<pt, pt> &out) {
    pt d = o2 - o1;
    T d2 = sq(d);
    if (sgn(d2) == 0) { assert(sgn(r1 - r2) != 0); return 0; }
    T pd = (d2 + r1 * r1 - r2 * r2) / (T)2.0;
    T h2 = r1 * r1 - pd * pd / d2;
    if (sgn(h2) >= 0) {
        pt p = o1 + d * pd / d2;
        pt h = perp(d) * sqrt(max((T)0.0, h2) / d2);
        out = {p - h, p + h};
    }
    return 1 + sgn(h2);
}

// Common tangents of (o1, r1) and (o2, r2). inner=true: cross tangents, false: outer.
// Appends {pt on c1, pt on c2} to out; returns count (0, 1, 2). Asserts not identical.
int tangents(pt o1, T r1, pt o2, T r2, bool inner, vector<pair<pt, pt>> &out) {
    if (inner) r2 = -r2;
    pt d = o2 - o1;
    T dr = r1 - r2, d2 = sq(d), h2 = d2 - dr * dr;
    if (sgn(d2) == 0 || sgn(h2) < 0) { assert(sgn(h2) != 0); return 0; }
    T h = sqrt(max((T)0.0, h2));
    for (T sign : {(T)-1, (T)1}) {
        pt v = (d * dr + perp(d) * h * sign) / d2;
        out.push_back({o1 + v * r1, o2 + v * r2});
        if (sgn(h2) == 0) break;
    }
    return 1 + (sgn(h2) > 0);
}

// Overlapping area of circles (o1, r1) and (o2, r2)
T circleCircleIntersectionArea(pt o1, T r1, pt o2, T r2) {
    T d = abs(o1 - o2);
    if (sgn(d - (r1 + r2)) >= 0) return 0.0;
    if (sgn(d - abs(r1 - r2)) <= 0) {
        T r = min(r1, r2);
        return PI * r * r;
    }
    T a1 = acos(clamp((r1 * r1 + d * d - r2 * r2) / ((T)2.0 * r1 * d), (T)-1.0, (T)1.0));
    T a2 = acos(clamp((r2 * r2 + d * d - r1 * r1) / ((T)2.0 * r2 * d), (T)-1.0, (T)1.0));
    T seg1 = r1 * r1 * a1 - (T)0.5 * r1 * r1 * sin((T)2.0 * a1);
    T seg2 = r2 * r2 * a2 - (T)0.5 * r2 * r2 * sin((T)2.0 * a2);
    return seg1 + seg2;
}