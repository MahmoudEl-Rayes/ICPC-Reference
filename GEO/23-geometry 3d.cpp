// NOTE: Do NOT combine with 01-init `#define x real()` / `#define y imag()` macros.
// Always wrap cross product (a ^ b) in parentheses due to low C++ operator precedence.
struct pt3 {
    T x, y, z;
    void read() { cin >> x >> y >> z; }
    pt3 operator+(const pt3 &o) const { return {x + o.x, y + o.y, z + o.z}; }
    pt3 operator-(const pt3 &o) const { return {x - o.x, y - o.y, z - o.z}; }
    pt3 operator*(T k) const { return {x * k, y * k, z * k}; }
    pt3 operator/(T k) const { return {x / k, y / k, z / k}; }
    friend pt3 operator*(T k, const pt3 &p) { return p * k; }

    T operator*(const pt3 &o) const { return x * o.x + y * o.y + z * o.z; } // Dot
    pt3 operator^(const pt3 &o) const { // Cross
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }

    T norm2() const { return (*this) * (*this); }
    T len() const { return sqrt(norm2()); }
    pt3 unit() const { T l = len(); return l < EPS ? pt3{0, 0, 0} : (*this) / l; }

    // Rodrigues' rotation: rotates vector CCW around 'axis' (through origin) by 'ang' radians
    pt3 rotate(pt3 axis, T ang) const {
        axis = axis.unit();
        if (axis.len() < EPS) return *this;
        T c = cos(ang), s = sin(ang);
        return (*this) * c + (axis ^ (*this)) * s + axis * ((axis * (*this)) * ((T)1.0 - c));
    }
};

// Infinite line (p -> q) and plane (point plane_pt, normal N). False if parallel.
bool linePlaneIntersect(pt3 p, pt3 q, pt3 plane_pt, pt3 N, pt3 &out) {
    T d = (q - p) * N;
    if (abs(d) < EPS) return false;
    out = p + (q - p) * (((plane_pt - p) * N) / d);
    return true;
}

// Infinite line (p1 -> p2) and sphere (center sc, radius r).
// Intersection points: p1 + mu * (p2 - p1). On segment iff mu in [0, 1].
bool intersectLineSphere(pt3 p1, pt3 p2, pt3 sc, T r, T &mu1, T &mu2) {
    pt3 dp = p2 - p1;
    T a = dp.norm2(), b = (T)2.0 * (dp * (p1 - sc)), c = (p1 - sc).norm2() - r * r;
    T delta = b * b - (T)4.0 * a * c;
    if (abs(a) < EPS || delta < -EPS) { mu1 = mu2 = 0; return false; }
    delta = sqrt(max((T)0.0, delta));
    mu1 = (-b + delta) / ((T)2.0 * a);
    mu2 = (-b - delta) / ((T)2.0 * a);
    return true;
}

pt3 tetraCenter(const pt3 &a, const pt3 &b, const pt3 &c, const pt3 &d) {
    return (a + b + c + d) / (T)4.0;
}

T tetraVolume(const pt3 &a, const pt3 &b, const pt3 &c, const pt3 &d) {
    return abs((a - d) * ((b - d) ^ (c - d))) / (T)6.0;
}

// rho = radius, phi = latitude [-PI/2, PI/2], theta = longitude [-PI, PI]
struct spherical { T rho, phi, theta; };

pt3 spherical2cartesian(spherical sp) {
    return {sp.rho * cos(sp.phi) * cos(sp.theta),
            sp.rho * cos(sp.phi) * sin(sp.theta),
            sp.rho * sin(sp.phi)};
}

spherical cartesian2spherical(pt3 p) {
    T rho = p.len();
    if (rho < EPS) return {0, 0, 0};
    return {rho, asin(clamp(p.z / rho, (T)-1.0, (T)1.0)), atan2(p.y, p.x)};
}

/* 3D Solid Formulas:
   Sphere:   V = (4/3) * PI * r^3     | Area = 4 * PI * r^2
   Cylinder: V = PI * r^2 * h         | Area = 2 * PI * r * (h + r)
   Cone:     V = (1/3) * PI * r^2 * h | Area = PI * r * (r + hypot(r, h))
   Regular n-gon base (side l, ang = PI/n): BaseArea = l^2 * n / (4 * tan(ang))
   Equilateral Pyramid (all edges = l, n in {3,4,5}): h = l * sqrt(1 - 1 / (4 * sin^2(ang)))
*/