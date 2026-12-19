// 1. Farey Sequence: all irreducible fractions in [0, 1] with denominator <= n.
// Complexity: O(N^2) (length ~ 3/PI^2 * N^2). Requires n >= 1.
vector<pair<int, int>> farey(int n) {
    if (n < 1) return {};
    vector<pair<int, int>> res;
    int a = 0, b = 1, c = 1, d = n;
    res.push_back({a, b});
    while (c <= n) {
        int k = (n + b) / d;
        int nc = k * c - a, nd = k * d - b;
        a = c; b = d; c = nc; d = nd;
        res.push_back({a, b});
    }
    return res;
}

// 2. Continued Fraction [a0; a1, ...] of m / n. Complexity: O(log(min(|m|, |n|))).
// Handles negative m and n (requires n != 0).
vector<long long> contFract(long long m, long long n) {
    assert(n != 0);
    if (n < 0) m = -m, n = -n;
    vector<long long> ans;
    while (n > 0) {
        long long q = m / n, r = m % n;
        if (r < 0) { r += n; q--; }
        ans.push_back(q);
        m = n; n = r;
    }
    return ans;
}
// 3. Integer K-th Root: returns floor(n^(1/k)) in O(log N). Requires n >= 0, k >= 1.
long long kthRoot(long long n, long long k) {
    assert(n >= 0 && k >= 1);
    if (n <= 1 || k == 1) return n;
    if (k >= 63) return 1; // 2^63 > LLONG_MAX
    auto fits = [&](long long a) {
        if (a <= 1) return true;
        long long p = 1;
        for (int j = 0; j < k; j++) {
            if (p > n / a) return false;
            p *= a;
        }
        return true;
    };
    long long r = (long long)powl((long double)n, 1.0L / k);
    while (r > 0 && !fits(r)) r--;
    while (fits(r + 1)) r++;
    return r;
}