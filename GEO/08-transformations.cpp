// Translates point p by vector v
pt translate(pt v, pt p) {
    return p + v;
}

// Scales point p about center c by factor
pt scale(pt c, T factor, pt p) {
    return c + (p - c) * factor;
}

// Rotates point p CCW around center c by 'a' radians (use -a for CW)
pt rot(pt p, T a, pt c = {0, 0}) {
    return c + (p - c) * pt(cos(a), sin(a));
}

// Similarity transform (translate + rotate + uniform scale, no reflection).
// Maps p -> fp and q -> fq (requires p != q), returns image of r.
pt linearTransfo(pt p, pt q, pt r, pt fp, pt fq) {
    return fp + (r - p) * (fq - fp) / (q - p);
}