using ll = long long;
using u128 = __uint128_t;

mt19937_64 rng(chrono::steady_clock::now().time_since_epoch().count());

// Complexity: O(log e)
// Computes (b^e) % m safely without 64-bit overflow using __uint128_t.
ll binpower_128(ll b, ll e, ll m) {
    ll r = 1 % m; b %= m;
    for (; e; e >>= 1, b = (u128)b * b % m)
        if (e & 1) r = (u128)r * b % m;
    return r;
}

// Complexity: O(7 * log n)
// Deterministic Miller-Rabin primality test for all 64-bit integers (n < 2^64).
bool is_prime_64(ll n) {
    if (n < 2) return false;
    for (ll p : {2, 3, 5, 7, 11, 13, 17}) if (n % p == 0) return n == p;
    int s = __builtin_ctzll(n - 1);
    ll d = (n - 1) >> s;
    // Jim Sinclair's 7 deterministic bases for all unsigned 64-bit integers
    for (ll a : {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL}) {
        if (a % n == 0) continue;
        ll x = binpower_128(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s && comp; r++) {
            x = (u128)x * x % n;
            if (x == n - 1) comp = false;
        }
        if (comp) return false;
    }
    return true;
}

// Complexity: Expected O(n^(1/4))
// Brent's Pollard's Rho with batched GCDs (batch size 128) to find a non-trivial factor of n.
ll pollard_rho(ll n) {
    if (n % 2 == 0) return 2;
    if (n % 3 == 0) return 3;
    if (n % 5 == 0) return 5;
    if (is_prime_64(n)) return n;

    auto f = [n](ll x, ll c) { return (ll)(((u128)x * x + c) % n); };
    ll c, x, y, q, g, xs;
    while (true) {
        x = y = rng() % (n - 2) + 2;
        c = rng() % (n - 1) + 1;
        g = q = 1;
        ll m = 128, l = 1;
        while (g == 1) {
            y = x;
            for (ll i = 1; i < l; i++) x = f(x, c);
            for (ll k = 0; k < l && g == 1; k += m) {
                xs = x; // Save checkpoint in case batched GCD hits n
                for (ll i = 0; i < m && i < l - k; i++) {
                    x = f(x, c);
                    q = (u128)q * (x > y ? x - y : y - x) % n;
                }
                g = std::gcd(q, n);
            }
            l *= 2;
        }
        // Backtrack step-by-step from checkpoint if batch product became a multiple of n
        if (g == n) {
            do {
                xs = f(xs, c);
                g = std::gcd(xs > y ? xs - y : y - xs, n);
            } while (g == 1);
        }
        if (g != n) return g;
    }
}

// Complexity: Expected O(n^(1/4))
// Appends all prime factors of n (with multiplicity, unordered) to `f`.
void factorize(ll n, vector<ll>& f) {
    if (n <= 1) return;
    if (is_prime_64(n)) { f.push_back(n); return; }
    ll div = pollard_rho(n);
    factorize(div, f);
    factorize(n / div, f);
}

// Complexity: Expected O(n^(1/4))
// Returns sorted prime factors of n (with multiplicity).
vector<ll> get_factors(ll n) {
    vector<ll> f;
    factorize(n, f);
    sort(f.begin(), f.end());
    return f;
}

// Complexity: O(n^(1/4) + d(n) log d(n)), where d(n) is the number of divisors.
// Generates and returns all positive divisors of n in ascending order.
vector<ll> get_all_divisors(ll n) {
    vector<ll> p = get_factors(n), d;
    auto dfs = [&](auto& self, int i, ll cur) -> void {
        if (i == (int)p.size()) { d.push_back(cur); return; }
        int j = i;
        while (j < (int)p.size() && p[j] == p[i]) j++;
        for (int k = i; k <= j; ++k) {
            self(self, j, cur);
            if (k < j) cur *= p[i]; // Guard prevents signed overflow on last iteration
        }
    };
    dfs(dfs, 0, 1);
    sort(d.begin(), d.end());
    return d;
}