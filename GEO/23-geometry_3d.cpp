// NOTE: Do NOT combine with `#define x real()` / `#define y imag()` macros.
using T = ld; // typedef long double ld;
const ld EPS = 1e-9L, PI = acosl(-1.0L);
mt19937 rng(chrono::steady_clock::now().time_since_epoch().count());

int sgn(T x) { return (x > EPS) - (x < -EPS); }

struct p3 {
    T x = 0, y = 0, z = 0;
    p3() {}
    p3(T x, T y, T z) : x(x), y(y), z(z) {}
    void read() { cin >> x >> y >> z; }
    p3 operator+(p3 p) const { return {x + p.x, y + p.y, z + p.z}; }
    p3 operator-(p3 p) const { return {x - p.x, y - p.y, z - p.z}; }
    p3 operator*(T d) const { return {x * d, y * d, z * d}; }
    p3 operator/(T d) const { return {x / d, y / d, z / d}; }
    friend p3 operator*(T d, p3 p) { return p * d; }
    bool operator==(p3 p) const { return !sgn(x - p.x) && !sgn(y - p.y) && !sgn(z - p.z); }
    bool operator!=(p3 p) const { return !(*this == p); }
    bool operator<(p3 p) const { return tie(x, y, z) < tie(p.x, p.y, p.z); }
};

const p3 ZERO = {0, 0, 0};
T operator|(p3 v, p3 w) { return v.x*w.x + v.y*w.y + v.z*w.z; } // dot
p3 operator*(p3 v, p3 w) { return {v.y*w.z - v.z*w.y, v.z*w.x - v.x*w.z, v.x*w.y - v.y*w.x}; } // cross
T sq(p3 v) { return v | v; }
ld abs(p3 v) { return sqrtl(sq(v)); }
p3 unit(p3 v) { ld l = abs(v); return l < EPS ? ZERO : v / l; }
ld angle(p3 v, p3 w) { return acosl(clamp((v | w) / abs(v) / abs(w), -1.0L, 1.0L)); }
T orient(p3 p, p3 q, p3 r, p3 s) { return ((q - p) * (r - p)) | (s - p); }
T orientByNormal(p3 p, p3 q, p3 r, p3 n) { return ((q - p) * (r - p)) | n; }

// Rodrigues' rotation: rotate v CCW around axis (through origin) by ang radians
p3 rotate(p3 v, p3 axis, ld ang) {
    axis = unit(axis);
    if (abs(axis) < EPS) return v;
    ld c = cosl(ang), s = sinl(ang);
    return v * c + (axis * v) * s + axis * ((axis | v) * (1.0L - c));
}

// Plane: n · p = d
struct plane {
    p3 n; T d;
    plane(p3 n, T d) : n(n), d(d) {}
    plane(p3 n, p3 p) : n(n), d(n | p) {}
    plane(p3 p, p3 q, p3 r) : plane((q - p) * (r - p), p) {}
    T side(p3 p) const { return (n | p) - d; }
    ld dist(p3 p) const { return fabsl(side(p)) / abs(n); }
    plane translate(p3 t) const { return {n, d + (n | t)}; }
    plane shiftUp(ld dist) const { return {n, d + dist * abs(n)}; }
    p3 proj(p3 p) const { return p - n * (side(p) / sq(n)); }
    p3 refl(p3 p) const { return p - n * (2 * side(p) / sq(n)); }
    p3 pickPoint() const {
        uniform_real_distribution<ld> U(0.0L, 1.0L);
        ld v1 = U(rng), v2 = U(rng);
        auto [a, b, c] = n;
        ld aa = fabsl(a), bb = fabsl(b), cc = fabsl(c);
        if (aa >= bb && aa >= cc && aa > EPS) return {(d - b*v1 - c*v2) / a, v1, v2};
        if (bb >= aa && bb >= cc && bb > EPS) return {v1, (d - a*v1 - c*v2) / b, v2};
        if (cc > EPS) return {v1, v2, (d - a*v1 - b*v2) / c};
        return ZERO;
    }
};

// Local 3D coordinate frame (3-pt orthonormal or 4-pt general affine)
struct coords {
    p3 o, dx, dy, dz;
    coords(p3 p, p3 q, p3 r) : o(p) {
        dx = unit(q - p); dz = unit(dx * (r - p)); dy = dz * dx;
    }
    coords(p3 p, p3 q, p3 r, p3 s) : o(p), dx(q - p), dy(r - p), dz(s - p) {}
    p3 pos3d(p3 p) const {
        p3 v = p - o; T det = (dx * dy) | dz;
        return {((v * dy) | dz) / det, ((dx * v) | dz) / det, ((dx * dy) | v) / det};
    }
};

// 3D Line: o + t * d
struct line3d {
    p3 d, o;
    line3d(p3 p, p3 q) : d(q - p), o(p) {}
    line3d(plane p1, plane p2) {
        d = p1.n * p2.n;
        o = (p2.n * p1.d - p1.n * p2.d) * d / sq(d);
    }
    ld sqDist(p3 p) const { return sq(d * (p - o)) / sq(d); }
    ld dist(p3 p) const { return sqrtl(sqDist(p)); }
    bool cmpProj(p3 p, p3 q) const { return (d | p) < (d | q); }
    p3 proj(p3 p) const { return o + d * ((d | (p - o)) / sq(d)); }
    p3 refl(p3 p) const { return proj(p) * 2 - p; }
    bool inter(plane p, p3 &out) const {
        T den = p.n | d;
        if (sgn(den) == 0) return false;
        out = o - d * (p.side(o) / den);
        return true;
    }
};

ld dist(line3d l1, line3d l2) {
    p3 n = l1.d * l2.d;
    if (n == ZERO) return l1.dist(l2.o);
    return fabsl((l2.o - l1.o) | n) / abs(n);
}
// Requires non-parallel lines
p3 closestOnL1(line3d l1, line3d l2) {
    p3 n2 = l2.d * (l1.d * l2.d);
    return l1.o + l1.d * (((l2.o - l1.o) | n2) / (l1.d | n2));
}

ld smallAngle(p3 v, p3 w) { return acosl(min(fabsl(v | w) / abs(v) / abs(w), 1.0L)); }
ld angle(plane p1, plane p2) { return smallAngle(p1.n, p2.n); }
ld angle(line3d l1, line3d l2) { return smallAngle(l1.d, l2.d); }
ld angle(plane p, line3d l) { return PI / 2 - smallAngle(p.n, l.d); }

bool isParallel(plane p1, plane p2) { return p1.n * p2.n == ZERO; }
bool isParallel(line3d l1, line3d l2) { return l1.d * l2.d == ZERO; }
bool isParallel(plane p, line3d l) { return sgn(p.n | l.d) == 0; }
bool isPerpendicular(plane p1, plane p2) { return sgn(p1.n | p2.n) == 0; }
bool isPerpendicular(line3d l1, line3d l2) { return sgn(l1.d | l2.d) == 0; }
bool isPerpendicular(plane p, line3d l) { return p.n * l.d == ZERO; }
line3d perpThrough(plane p, p3 o) { return {o, o + p.n}; }
plane perpThrough(line3d l, p3 o) { return {l.d, o}; }

// Segment, Triangle & Tetrahedron Helpers
ld distPtSeg(p3 a, p3 b, p3 p) {
    if (a == b) return abs(p - a);
    p3 ab = b - a;
    ld t = clamp(((p - a) | ab) / sq(ab), 0.0L, 1.0L);
    return abs(p - (a + ab * t));
}
bool onTri(p3 a, p3 b, p3 c, p3 p) {
    p3 n = (b - a) * (c - a);
    if (n == ZERO) return sgn(distPtSeg(a, b, p)) == 0 || sgn(distPtSeg(b, c, p)) == 0;
    if (sgn(n | (p - a)) != 0) return false;
    return sgn(((b - a) * (p - a)) | n) >= 0 &&
           sgn(((c - b) * (p - b)) | n) >= 0 &&
           sgn(((a - c) * (p - c)) | n) >= 0;
}
bool segPlaneInter(p3 a, p3 b, plane pl, p3 &out) {
    T sa = pl.side(a), sb = pl.side(b);
    if (sgn(sa) * sgn(sb) > 0 || sgn(sa - sb) == 0) return false;
    out = a + (b - a) * (sa / (sa - sb));
    return true;
}
p3 tetraCenter(p3 a, p3 b, p3 c, p3 d) { return (a + b + c + d) / 4.0L; }
ld tetraVolume(p3 a, p3 b, p3 c, p3 d) { return fabsl(orient(a, b, c, d)) / 6.0L; }

// Polygons & Polyhedra
p3 vectorArea2(const vector<p3> &p) {
    p3 S = ZERO;
    for (int i = 0, n = p.size(); i < n; i++) S = S + p[i] * p[(i + 1) % n];
    return S;
}
ld area(const vector<p3> &p) { return abs(vectorArea2(p)) / 2.0L; }

void reorient(vector<vector<p3>> &fs) {
    int n = fs.size();
    vector<vector<pair<int, bool>>> g(n);
    map<pair<p3, p3>, int> es;
    for (int u = 0; u < n; u++)
        for (int i = 0, m = fs[u].size(); i < m; i++) {
            p3 a = fs[u][i], b = fs[u][(i + 1) % m];
            if (es.count({a, b})) { int v = es[{a, b}]; g[u].push_back({v, 1}); g[v].push_back({u, 1}); }
            else if (es.count({b, a})) { int v = es[{b, a}]; g[u].push_back({v, 0}); g[v].push_back({u, 0}); }
            else es[{a, b}] = u;
        }
    vector<bool> vis(n), flip(n);
    for (int st = 0; st < n; st++) if (!vis[st]) {
        vis[st] = true; queue<int> q; q.push(st);
        while (!q.empty()) {
            int u = q.front(); q.pop();
            for (auto [v, same] : g[u]) if (!vis[v]) {
                vis[v] = true; flip[v] = flip[u] ^ same; q.push(v);
            }
        }
    }
    for (int u = 0; u < n; u++) if (flip[u]) reverse(fs[u].begin(), fs[u].end());
}

ld volume(const vector<vector<p3>> &fs) {
    ld vol6 = 0;
    for (auto &f : fs) vol6 += (vectorArea2(f) | f[0]);
    return fabsl(vol6) / 6.0L;
}

// O(N^2) 3D Convex Hull -> outward-oriented faces {a,b,c}
// Assumes no 4 coplanar pts (add ~1e-9 random jitter if input may be coplanar)
struct face { int a, b, c; p3 n; };
vector<face> hull3d(const vector<p3> &p) {
    int n = p.size();
    if (n < 4) return {};
    auto mk = [&](int a, int b, int c) { return face{a, b, c, (p[b] - p[a]) * (p[c] - p[a])}; };
    vector<face> cur;
    auto add = [&](int a, int b, int c, int d) {
        face f = mk(a, b, c);
        if ((f.n | (p[d] - p[a])) > 0) swap(f.b, f.c), f.n = f.n * -1;
        cur.push_back(f);
    };
    add(0, 1, 2, 3); add(0, 1, 3, 2); add(0, 2, 3, 1); add(1, 2, 3, 0);
    vector<vector<int>> dead(n, vector<int>(n));
    for (int i = 4; i < n; i++) {
        vector<face> nxt;
        for (auto &f : cur) {
            if ((f.n | (p[i] - p[f.a])) > EPS)
                dead[f.a][f.b] = dead[f.b][f.c] = dead[f.c][f.a] = i;
            else nxt.push_back(f);
        }
        for (auto &f : cur) if (dead[f.a][f.b] == i) {
            int e[3][2] = {{f.a, f.b}, {f.b, f.c}, {f.c, f.a}};
            for (auto &[u, v] : e)
                if (dead[v][u] != i) nxt.push_back(mk(u, v, i));
        }
        cur.swap(nxt);
    }
    return cur;
}

// Spherical Geometry (lat in [-PI/2, PI/2], lon in [-PI, PI], radians; deg -> * PI/180)
struct sphCoord { ld r, lat, lon; };
p3 toCart(sphCoord s) {
    return {s.r * cosl(s.lat) * cosl(s.lon), s.r * cosl(s.lat) * sinl(s.lon), s.r * sinl(s.lat)};
}
sphCoord toSph(p3 p) {
    ld r = abs(p);
    if (r < EPS) return {0, 0, 0};
    return {r, asinl(clamp(p.z / r, -1.0L, 1.0L)), atan2l(p.y, p.x)};
}
// Returns 0/1/2; points are l.o + mu1*l.d, l.o + mu2*l.d (on seg [a,b] iff mu in [0,1])
int sphereLine(p3 o, ld r, line3d l, ld &mu1, ld &mu2) {
    ld d2 = sq(l.d), h2 = r * r - l.sqDist(o);
    if (d2 < EPS || h2 < -EPS) return 0;
    if (h2 < 0) h2 = 0;
    ld t = (l.d | (o - l.o)) / d2, dt = sqrtl(h2 / d2);
    mu1 = t - dt; mu2 = t + dt;
    return 1 + (h2 > EPS);
}
int sphereLine(p3 o, ld r, line3d l, pair<p3, p3> &out) {
    ld m1, m2; int cnt = sphereLine(o, r, l, m1, m2);
    if (cnt) out = {l.o + l.d * m1, l.o + l.d * m2};
    return cnt;
}
// -1 identical, 0 disjoint, 1 tangent (c=pt), 2 circle (center c, normal n, radius rc)
int sphereSphere(p3 o1, ld r1, p3 o2, ld r2, p3 &c, p3 &n, ld &rc) {
    p3 d = o2 - o1; ld D = abs(d);
    if (sgn(D) == 0) return sgn(r1 - r2) == 0 ? -1 : 0;
    if (D > r1 + r2 + EPS || D + min(r1, r2) < max(r1, r2) - EPS) return 0;
    ld x = (D*D + r1*r1 - r2*r2) / (2 * D), h2 = r1*r1 - x*x;
    n = d / D; c = o1 + n * x; rc = sqrtl(max(0.0L, h2));
    return 1 + (h2 > EPS);
}
ld greatCircleDist(p3 o, ld r, p3 a, p3 b) { return r * angle(a - o, b - o); }
bool validSegment(p3 a, p3 b) { return a * b != ZERO || sgn(a | b) > 0; }

bool properInter(p3 a, p3 b, p3 c, p3 d, p3 &out) {
    p3 ab = a * b, cd = c * d;
    int oa = sgn(cd | a), ob = sgn(cd | b), oc = sgn(ab | c), od = sgn(ab | d);
    out = ab * cd * od;
    return oa * ob < 0 && oc * od < 0 && oa * oc < 0;
}
bool onSphSegment(p3 a, p3 b, p3 p) {
    p3 n = a * b;
    if (n == ZERO) return a * p == ZERO && sgn(a | p) > 0;
    return sgn(n | p) == 0 && sgn(n | (a * p)) >= 0 && sgn(n | (b * p)) <= 0;
}
struct directionSet : vector<p3> {
    using vector::vector;
    void insert(p3 p) {
        for (p3 q : *this) if (p * q == ZERO && sgn(p | q) > 0) return;
        push_back(p);
    }
};
directionSet intersSph(p3 a, p3 b, p3 c, p3 d) {
    assert(validSegment(a, b) && validSegment(c, d));
    p3 out;
    if (properInter(a, b, c, d, out)) return {out};
    directionSet s;
    if (onSphSegment(c, d, a)) s.insert(a);
    if (onSphSegment(c, d, b)) s.insert(b);
    if (onSphSegment(a, b, c)) s.insert(c);
    if (onSphSegment(a, b, d)) s.insert(d);
    return s;
}
ld angleSph(p3 a, p3 b, p3 c) { return angle(a * b, a * c); }
ld orientedAngleSph(p3 a, p3 b, p3 c) {
    return sgn((a * b) | c) >= 0 ? angleSph(a, b, c) : 2 * PI - angleSph(a, b, c);
}
ld areaOnSphere(ld r, const vector<p3> &p) {
    int n = p.size(); ld sum = -(n - 2) * PI;
    for (int i = 0; i < n; i++) sum += orientedAngleSph(p[(i + 1) % n], p[(i + 2) % n], p[i]);
    return r * r * sum;
}
// 0 outside, +1 inside (outward faces), -1 inside (inward faces) around q
int windingNumber3D(const vector<vector<p3>> &fs, p3 q = ZERO) {
    ld sum = 0;
    for (auto f : fs) {
        for (auto &pt : f) pt = pt - q;
        sum += remainderl(areaOnSphere(1, f), 4 * PI);
    }
    return llround(sum / (4 * PI));
}

// 4x4 Homogeneous Transform Matrix (for composing multiple transforms)
struct mat4 {
    T m[4][4]{};
    mat4() { for (int i = 0; i < 4; i++) m[i][i] = 1; }
    mat4 operator*(const mat4 &o) const {
        mat4 r;
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {
            r.m[i][j] = 0;
            for (int k = 0; k < 4; k++) r.m[i][j] += m[i][k] * o.m[k][j];
        }
        return r;
    }
    p3 transform(p3 p) const {
        ld x = m[0][0]*p.x + m[0][1]*p.y + m[0][2]*p.z + m[0][3];
        ld y = m[1][0]*p.x + m[1][1]*p.y + m[1][2]*p.z + m[1][3];
        ld z = m[2][0]*p.x + m[2][1]*p.y + m[2][2]*p.z + m[2][3];
        ld w = m[3][0]*p.x + m[3][1]*p.y + m[3][2]*p.z + m[3][3];
        if (w != 1 && fabsl(w) > EPS) x /= w, y /= w, z /= w;
        return {x, y, z};
    }
    static mat4 translate(T tx, T ty, T tz) {
        mat4 r; r.m[0][3] = tx; r.m[1][3] = ty; r.m[2][3] = tz; return r;
    }
    static mat4 scale(T sx, T sy, T sz) {
        mat4 r; r.m[0][0] = sx; r.m[1][1] = sy; r.m[2][2] = sz; return r;
    }
    static mat4 rotateAxis(p3 axis, ld ang) {
        axis = unit(axis);
        ld x = axis.x, y = axis.y, z = axis.z, c = cosl(ang), s = sinl(ang), t = 1 - c;
        mat4 r;
        r.m[0][0] = t*x*x + c;   r.m[0][1] = t*x*y - s*z; r.m[0][2] = t*x*z + s*y;
        r.m[1][0] = t*x*y + s*z; r.m[1][1] = t*y*y + c;   r.m[1][2] = t*y*z - s*x;
        r.m[2][0] = t*x*z - s*y; r.m[2][1] = t*y*z + s*x; r.m[2][2] = t*z*z + c;
        return r;
    }
};
/* 3D Solid Formulas:
   Sphere:   V = (4/3)*PI*r^3     | A = 4*PI*r^2
   Cylinder: V = PI*r^2*h         | A = 2*PI*r*(h + r)
   Cone:     V = (1/3)*PI*r^2*h   | A = PI*r*(r + hypot(r, h))
   Reg n-gon (side l, a = PI/n):  BaseA = l^2 * n / (4 * tan(a))
   Equilat. Pyramid (edge l, n in {3,4,5}): h = l * sqrt(1 - 1 / (4*sin^2(a)))
*/