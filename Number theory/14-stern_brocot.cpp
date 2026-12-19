// Finds fraction {p, q} with smallest denominator q (then smallest p) strictly in (a/b, c/d).
// Requires 0 <= a/b < c/d with b > 0, d > 0. Complexity: O(log(max(b, d))).
pair<long long, long long> simplestFraction(long long a, long long b, long long c, long long d) {
    long long k = a / b;
    a -= k * b;
    c -= k * d;
    if (c > d) return {k + 1, 1};
    if (a == 0) {
        long long q = d / c + 1;
        return {k * q + 1, q};
    }
    auto [q, p] = simplestFraction(d, c, b, a);
    return {k * q + p, q};
}