// Computes the dot product. Positive if angle < 90, 0 if 90, negative if > 90.
T dot(pt v, pt w) {
    return v.x * w.x + v.y * w.y;
}