
const ll mod = (119 << 23) + 1; // = 998244353
int modpow(int b, int e, int m) {
    int ans = 1;
    for (; e; b = (ll)b * b % m, e /= 2)
        if (e & 1) ans = (ll)ans * b % m;
    return ans;
}
// Naive conv: O(|a|*|b|), works for ANY prime mod (uses __int128, 64-bit GCC/Clang).
// Drop-in replaceable with NTT conv(const vector<int>&, const vector<int>&).
vector<int> conv(const vector<int>& a, const vector<int>& b) {
    if (a.empty() || b.empty()) return {};
    int n = (int)a.size(), m = (int)b.size(), s = n + m - 1;
    vector<__int128> r(s, 0);
    for (int i = 0; i < n; ++i) {
        if (!a[i]) continue;
        for (int j = 0; j < m; ++j)
            r[i + j] += 1LL * a[i] * b[j];
    }
    vector<int> res(s);
    for (int i = 0; i < s; ++i) {
        res[i] = (int)(r[i] % mod);
        if (res[i] < 0) res[i] += mod;
    }
    return res;
}
// Returns [x^k] (P(x) / Q(x)) mod MOD, requires Q[0] % MOD != 0.
// Time: O(d^2 log k) with naive conv | O(d log d log k) with NTT.
int bostan_mori(vector<int> P, vector<int> Q, ll k) {

    // you can remove this 2 line if P and Q is normlized
    for (int& x : P) { x %= mod; if (x < 0) x += mod; }
    for (int& x : Q) { x %= mod; if (x < 0) x += mod; }
    while (k > 0&&!P.empty()) {
        vector<int> Q_neg = Q;
        for (size_t i = 1; i < Q_neg.size(); i += 2) {
            if (Q_neg[i] != 0) Q_neg[i] = mod - Q_neg[i];
        }
        vector<int> U = conv(P, Q_neg);
        vector<int> V = conv(Q, Q_neg);

        vector<int> next_P, next_Q;
        next_P.reserve((U.size() + 1) / 2);
        next_Q.reserve((V.size() + 1) / 2);

        for (size_t i = (k & 1); i < U.size(); i += 2) {
            next_P.push_back(U[i]);
        }
        for (size_t i = 0; i < V.size(); i += 2) {
            next_Q.push_back(V[i]);
        }

        P = move(next_P);
        Q = move(next_Q);
        k >>= 1;
    }
    if (P.empty()) return 0;
    return (int)(1LL * P[0] * modpow(Q[0], mod - 2,mod) % mod);
}

// Solves a_i = sum_{j=1..d} c_j * a_{i-j} (mod mod)
// a = {a_0, ..., a_{d-1}}, c = {c_1, ..., c_d}

int kth_linear_recurrence(vector<int> a, const vector<int>& c, ll k) {
    if (k < (ll)a.size()) {
        int x = a[k] % mod;
        return x < 0 ? x + mod : x;
    }
    int d = (int)c.size();
    if (d == 0) return 0;
    a.resize(d);
    for (int& x : a) { x %= mod; if (x < 0) x += mod; }
    vector<int> Q(d + 1);
    Q[0] = 1;
    for (int i = 0; i < d; ++i) {
        int ci = c[i] % mod;
        if (ci < 0) ci += mod;
        Q[i + 1] = ci ? mod - ci : 0;
    }
    vector<int> P = conv(a, Q);
    P.resize(d);
    return bostan_mori(move(P), move(Q), k);
}
//------- 2. Berlekamp-Massey ----------------------------------------------------
// Finds shortest c = {c_1..c_d} s.t. s[i] = sum_{j=1..d} c[j-1] * s[i-j].
// Time: O(n^2) | Space: O(n). Requires >= 2*d terms to guarantee uniqueness.
// Note: Works for ANY prime mod (independent of NTT).
vector<int> berlekamp_massey(vector<int> s) {
    int n = (int)s.size(), L = 0, m = 0;
    for (int& x : s) { x %= mod; if (x < 0) x += mod; }
    vector<int> C(n), B(n), T;
    C[0] = B[0] = 1;
    ll b = 1;
    for (int i = 0; i < n; ++i) {
        ++m;
        ll d = s[i];
        for (int j = 1; j <= L; ++j)
            d = (d + 1LL * C[j] * s[i - j]) % mod;
        if (!d) continue;
        T = C;
        ll coef = d * modpow(b, mod - 2,mod) % mod;
        for (int j = m; j < n; ++j) {
            C[j] = (C[j] - coef * B[j - m]) % mod;
            if (C[j] < 0) C[j] += mod;
        }
        if (2 * L > i) continue;
        L = i + 1 - L;
        B = T;
        b = d;
        m = 0;
    }
    C.resize(L + 1);
    C.erase(C.begin());
    for (int& x : C) x = (x == 0 ? 0 : mod - x);
    return C;
}
// Guesses recurrence from prefix s and returns s[k] (0-indexed).
// Time: O(|s|^2 + d log d log k).
//  Time: O(|s|^2 + d^2 log k). without NTT
int guess_kth(const vector<int>& s, ll k) {
    if (k < (ll)s.size()) return (s[k] % mod + mod) % mod;
    return kth_linear_recurrence(s, berlekamp_massey(s), k);
}
