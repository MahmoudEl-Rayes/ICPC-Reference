using ll = long long;

ll exgcd(ll a, ll b, ll &x, ll &y) {
    if (!b) return x = 1, y = 0, a;
    ll g = exgcd(b, a % b, y, x);
    return y -= a / b * x, g;
}

ll inv(ll a, ll m) {
    ll x, y;
    exgcd(a % m, m, x, y);
    return (x % m + m) % m;
}

// Batch nCr % m for ANY m (requires max(p^a) <= ~1e7).
// Time: O(sum(p^a) + Q * sum(log_p n)) | Memory: O(max(p^a))
vector<ll> general_lucas(ll m, const vector<pair<ll, ll>> &qs) {
    int Q = qs.size();
    vector<ll> ans(Q, 0);
    vector<ll> pref; // Fixed: ll prevents overflow when p^a > 46340
    if (m <= 1) return ans;

    auto work = [&](ll p, int a, ll pa) {
        pref.assign(pa + 1, 1);
        for (ll i = 1; i <= pa; i++)
            pref[i] = i % p ? pref[i - 1] * i % pa : pref[i - 1];

        bool flip = !(p == 2 && a >= 3);
        auto f = [&](ll n) {
            ll res = 1;
            for (; n; n /= p) {
                if (flip && (n / pa & 1)) res = pa - res;
                res = res * pref[n % pa] % pa;
            }
            return res;
        };

        ll c = (__int128)(m / pa) * inv(m / pa, pa) % m;
        for (int i = 0; i < Q; i++) {
            auto [n, k] = qs[i];
            if (k < 0 || k > n) continue;
            ll e = 0;
            for (ll t = n; t /= p; ) e += t;
            for (ll t = k; t /= p; ) e -= t;
            for (ll t = n - k; t /= p; ) e -= t;
            if (e >= a) continue;

            ll rem = f(n) * inv(f(k) * f(n - k) % pa, pa) % pa;
            while (e--) rem = rem * p % pa;
            ans[i] = (ans[i] + (__int128)rem * c) % m;
        }
    };

    ll t = m;
    for (ll p = 2; p <= t / p; p++) if (t % p == 0) {
        int a = 0; ll pa = 1;
        while (t % p == 0) t /= p, a++, pa *= p;
        work(p, a, pa);
    }
    if (t > 1) work(t, 1, t);
    return ans;
}