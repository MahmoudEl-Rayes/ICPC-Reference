// Returns true if points a, b, c lie on the same straight line.
// Note: unnormalized cross product scales with vector lengths (watch EPS on huge/tiny coords).
bool isCollinear(pt a, pt b, pt c) {
    return sgn(cross(b - a, c - a)) == 0;
}