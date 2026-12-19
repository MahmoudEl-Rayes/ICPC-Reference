// Returns true if vectors v and w are perpendicular (also true if either is (0, 0))
bool isPerp(pt v, pt w) {
    return sgn(dot(v, w)) == 0;
}
// Rotates vector p by 90 degrees CCW (use -perp(p) or {p.y, -p.x} for 90 CW)
pt perp(pt p) {
    return {-p.y, p.x};
}