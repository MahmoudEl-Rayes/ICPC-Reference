// Pell's Equation: solves x^2 - n * y^2 = 1 for positive integer solutions (x, y).
// Uses unsigned __int128 (u64 overflows even at n = 61, k = 3 or n = 109, k = 2).
// Returns empty vector if n is a perfect square or k <= 0.
using u128 = unsigned __int128;

struct PellSol { u128 x, y; };

vector<unsigned long long> sqrtContinuedFraction(unsigned long long n, unsigned long long a0) {
    vector<unsigned long long> ans;
    unsigned long long m = 0, d = 1, a = a0;
    while (a != 2 * a0) {
        m = d * a - m;
        d = (n - m * m) / d;
        a = (a0 + m) / d;
        ans.push_back(a);
    }
    return ans;
}

vector<PellSol> solvePell(unsigned long long n, int k = 1) {
    if (k <= 0) return {};
    unsigned long long a0 = (unsigned long long)sqrtl(n);
    while ((u128)(a0 + 1) * (a0 + 1) <= n) a0++;
    while ((u128)a0 * a0 > n) a0--;
    if ((u128)a0 * a0 == n) return {};

    vector<unsigned long long> a = sqrtContinuedFraction(n, a0);
    a.insert(a.begin(), a0);
    int cycle = (int)a.size() - 1;
    int limit = (cycle % 2 == 0) ? (cycle - 1) : (2 * cycle - 1);
    if (cycle % 2 != 0) {
        for (int i = 1; i <= cycle; i++) a.push_back(a[i]);
    }

    u128 p_prev = 1, p_curr = a[0], q_prev = 0, q_curr = 1;
    for (int i = 1; i <= limit; i++) {
        u128 p_nxt = a[i] * p_curr + p_prev;
        u128 q_nxt = a[i] * q_curr + q_prev;
        p_prev = p_curr; p_curr = p_nxt;
        q_prev = q_curr; q_curr = q_nxt;
    }

    u128 x1 = p_curr, y1 = q_curr, cx = x1, cy = y1;
    vector<PellSol> res = {{x1, y1}};
    for (int i = 1; i < k; i++) {
        u128 nx = x1 * cx + (u128)n * y1 * cy;
        u128 ny = x1 * cy + y1 * cx;
        res.push_back({nx, ny});
        cx = nx; cy = ny;
    }
    return res;
}