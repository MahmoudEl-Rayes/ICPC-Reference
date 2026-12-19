typedef long double T;
constexpr T EPS = 1e-9;
typedef complex<T> pt;
#define x real()
#define y imag()
const T PI = acosl(-1.0L);
// Returns the squared magnitude of vector p (i.e., |p|^2)
T sq(pt p) {
    return p.x * p.x + p.y * p.y;
}
// Sign function with epsilon tolerance: returns 1 if val > EPS, -1 if val < -EPS, 0 otherwise
int sgn(T val) {
    if (val > EPS) return 1;
    if (val < -EPS) return -1;
    return 0;
}
// a == b: 0 | a > b: 1 | a < b: -1
int dcmp(T a, T b) {
    return sgn(a-b);
}