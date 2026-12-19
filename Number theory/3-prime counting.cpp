// Complexity: O(N^(3/4)). Fast up to 10^11.
// Counts total number of primes from 1 to N.
ll count_primes_up_to_n(ll n) {
    if (n <= 1) return 0;
    ll v = sqrtl(n);
    vector<ll> higher(v + 1), lower(v + 1);
    for (ll i = 1; i <= v; ++i) {
        lower[i] = i - 1;
        higher[i] = n / i - 1;
    }
    for (ll p = 2; p <= v; ++p) {
        if (lower[p] == lower[p - 1]) continue;
        ll p_cnt = lower[p - 1], q = p * p, end = min(v, n / q);
        for (ll i = 1; i <= end; ++i) {
            ll d = i * p;
            higher[i] -= (d <= v ? higher[d] : lower[n / d]) - p_cnt;
        }
        for (ll i = v; i >= q; --i) lower[i] -= lower[i / p] - p_cnt;
    }
    return higher[1];
}

// Counts total number of primes in range [L, R].
// Complexity: O((R - L + sqrt(R)) log log R) time, O(R - L + sqrt(R)) bits space.
// Fast for R <= 10^14 and R - L <= 10^7.
int count_primes_in_range(ll L, ll R) {
    if (L > R) return 0;
    ll limit = sqrtl(R);
    vector<bool> mark(limit + 1, false);
    vector<ll> primes;
    for (ll i = 2; i <= limit; ++i) {
        if (!mark[i]) {
            primes.push_back(i);
            for (ll j = i * i; j <= limit; j += i) mark[j] = true;
        }
    }
    vector<bool> is_prime(R - L + 1, true);
    for (ll p : primes) {
        ll start = max(p * p, (L + p - 1) / p * p);
        for (ll j = start; j <= R; j += p) is_prime[j - L] = false;
    }
    if (L == 1) is_prime[0] = false;
    int count = 0;
    for (ll i = 0; i <= R - L; ++i) if (is_prime[i]) count++;
    return count;
}