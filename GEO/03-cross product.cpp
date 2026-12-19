// > 0: w is CCW (left) of v | < 0: CW (right) | == 0: collinear
// |cross(v, w)| = area of parallelogram (2 * triangle area)
T cross(pt v, pt w) {
    return v.x * w.y - v.y * w.x;
}