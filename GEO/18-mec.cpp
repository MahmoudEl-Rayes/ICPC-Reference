// True if point p is inside or on circle c = {center, radius}
bool inCircle(pair<pt, T> c, pt p) {
    return abs(c.first - p) <= c.second + EPS;
}

// Circle with segment AB as diameter
pair<pt, T> circle2(pt a, pt b) {
    return {(a + b) / (T)2.0, abs(a - b) / (T)2.0};
}

// Minimum Enclosing Circle (Welzl's iterative algorithm). O(N) expected time, O(1) extra space.
// Requires circumCircle() from 13-circles.
pair<pt, T> mec(vector<pt> p) {
    if (p.empty()) return {{0, 0}, 0};
    mt19937 rng(1337);
    shuffle(p.begin(), p.end(), rng);

    pair<pt, T> c = {p[0], 0};
    int n = p.size();
    for (int i = 1; i < n; ++i) {
        if (inCircle(c, p[i])) continue;
        c = {p[i], 0};
        for (int j = 0; j < i; ++j) {
            if (inCircle(c, p[j])) continue;
            c = circle2(p[i], p[j]);
            for (int k = 0; k < j; ++k) {
                if (inCircle(c, p[k])) continue;
                c = circumCircle(p[i], p[j], p[k]);
            }
        }
    }
    return c;
}