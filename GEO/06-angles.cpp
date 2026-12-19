// Cross product of AB and AC.
// > 0: C is CCW (left) of AB | < 0: CW (right) | == 0: collinear
T orient(pt a, pt b, pt c) {
    return cross(b - a, c - a);
}

// Smallest angle between non-zero vectors v and w in [0, PI] (radians)
T angle(pt v, pt w) {
    return atan2l(fabsl(cross(v, w)), dot(v, w));
}

// Signed smallest angle from ray ab to ray ac in (-PI, PI] (+ CCW, - CW)
T angleTravelled(pt a, pt b, pt c) {
    T res = atan2l(cross(b - a, c - a), dot(b - a, c - a));
    return res <= -PI + EPS ? PI : res;
}

// CCW angle from ray ab to ray ac in [0, 2*PI) (radians)
T orientedAngle(pt a, pt b, pt c) {
    T res = atan2l(cross(b - a, c - a), dot(b - a, c - a));
    if (res < 0) res += 2 * PI;
    if (res >= 2 * PI-EPS) res = 0; // guard -1e-25 + 2*PI rounding to 2*PI
    return res;
}

// Checks if ray ap is inside the CCW angle from ray ab to ray ac (inclusive).
// Assumes a, b, c are not collinear.
bool inAngle(pt a, pt b, pt c, pt p) {
    T abp = orient(a, b, p), acp = orient(a, c, p), abc = orient(a, b, c);
    assert(sgn(abc) != 0);
    if (sgn(abc) > 0) return sgn(abp) >= 0 && sgn(acp) <= 0;
    return sgn(abp) >= 0 || sgn(acp) <= 0;
}