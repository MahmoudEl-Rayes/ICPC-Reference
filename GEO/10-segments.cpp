// True if p is inside or on the circle with diameter AB (angle APB >= 90 deg)
bool inDisk(pt a, pt b, pt p) {
    return sgn(dot(a - p, b - p)) <= 0;
}

// True if c lies on segment AB (including endpoints A and B)
bool onSegment(pt a, pt b, pt c) {
    return sgn(orient(a, b, c)) == 0 && inDisk(a, b, c);
}

// True if segments AB and CD intersect strictly at a single interior point (stored in out)
bool properInter(pt a, pt b, pt c, pt d, pt &out) {
    T oa = orient(c, d, a), ob = orient(c, d, b),
      oc = orient(a, b, c), od = orient(a, b, d);
    if (sgn(oa) * sgn(ob) < 0 && sgn(oc) * sgn(od) < 0) {
        out = (a * ob - b * oa) / (ob - oa);
        return true;
    }
    return false;
}

// Returns intersection of segments AB and CD:
// size 0 = no inter | size 1 = single point | size 2 = endpoints of overlapping segment
vector<pt> inters(pt a, pt b, pt c, pt d) {
    pt out;
    if (properInter(a, b, c, d, out)) return {out};
    vector<pt> res;
    auto add = [&](pt p) {
        for (pt q : res) if (abs(p - q) <= EPS) return;
        res.push_back(p);
    };
    if (onSegment(c, d, a)) add(a);
    if (onSegment(c, d, b)) add(b);
    if (onSegment(a, b, c)) add(c);
    if (onSegment(a, b, d)) add(d);
    return res;
}

// Shortest distance from point p to finite segment AB (requires line struct)
T segPoint(pt a, pt b, pt p) {
    if (abs(a - b) > EPS) {
        line l(a, b);
        if (l.cmpProj(a, p) && l.cmpProj(p, b))
            return l.dist(p);
    }
    return min(abs(p - a), abs(p - b));
}

// Shortest distance between finite segments AB and CD (0 if they intersect/touch)
T segSeg(pt a, pt b, pt c, pt d) {
    pt dummy;
    if (properInter(a, b, c, d, dummy)) return 0;
    return min({
        segPoint(a, b, c), segPoint(a, b, d),
        segPoint(c, d, a), segPoint(c, d, b)
    });
}