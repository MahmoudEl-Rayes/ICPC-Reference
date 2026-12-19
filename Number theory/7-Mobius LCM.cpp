const int N = 1e6 + 5; // Set to max(N, max(A[i])) + 5
const ll MOD = 1e9 + 7; // or 998244353
const ll INV2 = (MOD + 1) / 2;

vector<int> prime;
bitset<N> comps;
int phi[N], mu[N];
ll pref[N];          // Prefix sum of mu or phi
ll g[N], pref_g[N];  // g(t) = t * sum_{d|t} mu(d)*d (mod MOD)

void sieve() {
    phi[1] = 1;
    mu[1] = 1;
    g[1] = 1;
    comps[0] = comps[1] = true;

    for (int i = 2; i < N; i++) {
        if (!comps[i]) {
            phi[i] = i - 1;
            mu[i] = -1;
            g[i] = (1LL * i * (1 - i)) % MOD;
            if (g[i] < 0) g[i] += MOD;
            prime.push_back(i);
        }
        for (int j = 0; j < (int)prime.size() && 1LL * prime[j] * i < N; j++) {
            int p = prime[j], x = p * i;
            comps[x] = true;
            if (i % p == 0) {
                phi[x] = phi[i] * p;
                mu[x] = 0;
                g[x] = g[i] * p % MOD;
                break;
            } else {
                phi[x] = phi[i] * (p - 1);
                mu[x] = -mu[i];
                g[x] = g[i] * g[p] % MOD;
            }
        }
    }

    for (int i = 1; i < N; i++) {
        // Swap mu[i] with phi[i] for sum of gcd
        pref[i] = pref[i - 1] + mu[i];
        pref_g[i] = (pref_g[i - 1] + g[i]) % MOD;
    }
}

// Sum of lcm(i, j) for 1 <= i <= n, 1 <= j <= m (mod MOD)
// Time: O(sqrt(n) + sqrt(m))
ll calc_lcm(int n, int m) {
    auto sum_to = [](ll x) { return (x * (x + 1) / 2) % MOD; };
    int lim = min(n, m);
    ll ans = 0;
    for (int l = 1, r; l <= lim; l = r + 1) {
        ll q = n / l;
        ll p = m / l;
        r = min(n / q, m / p);
        ll range_g = (pref_g[r] - pref_g[l - 1] + MOD) % MOD;
        ans = (ans + range_g * sum_to(q) % MOD * sum_to(p)) % MOD;
    }
    // For unordered pairs (1 <= i < j <= n) when n == m:
    // ans = (ans - sum_to(n) + MOD) % MOD * INV2 % MOD;
    return ans;
}

// Sum of lcm(a[i], a[j]) for all ordered pairs 1 <= i, j <= n (mod MOD)
// Time: O(n + mx * log(mx)), where mx = max(a)
int frq[N];
ll solve_array_lcm(const vector<int>& a) {
    int mx = 0;
    ll elem_sum = 0;
    for (int x : a) {
        frq[x]++;
        mx = max(mx, x);
        elem_sum = (elem_sum + x) % MOD;
    }
    ll ans = 0;
    for (int t = 1; t <= mx; t++) {
        ll s = 0;
        for (int m = t, k = 1; m <= mx; m += t, k++) {
            s += 1LL * frq[m] * k;
        }
        s %= MOD;
        ans = (ans + g[t] * (s * s % MOD)) % MOD;
    }
    for (int x : a) frq[x] = 0;

    // For unordered pairs (1 <= i < j <= n):
    // return (ans - elem_sum + MOD) % MOD * INV2 % MOD;
    return ans;
}