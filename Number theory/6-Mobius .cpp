const int N = 1e5 + 5;
vector<int> prime;
bitset<N> comps;
int phi[N], mu[N];
ll pref[N]; // Must be long long for phi prefix sums
void sieve() {
    phi[1] = 1;
    mu[1] = 1;
    comps[0]=comps[1]=true;
    for (int i = 2; i < N; i++) {
        if (!comps[i]) {
            phi[i] = i - 1;
            mu[i] = -1;
            prime.push_back(i);
        }
        for (int j = 0; j < (int)prime.size() && 1LL * prime[j] * i < N; j++) {
            int x = prime[j] * i;
            comps[x] = true;
            if (i % prime[j] == 0) {
                phi[x] = phi[i] * prime[j];
                mu[x] = 0;
                break;
            } else {
                phi[x] = phi[i] * (prime[j] - 1);
                mu[x] = -mu[i];
            }
        }
    }

    for (int i = 1; i < N; i++) {
        // Swap mu[i] with phi[i] for sum of gcd
        pref[i] = pref[i - 1] + mu[i];
    }
}

// Coprime pairs (with mu) OR sum of gcd(i, j) (with phi) for 1 <= i <= n, 1 <= j <= m
// Time: O(sqrt(n) + sqrt(m))
ll calc(int n, int m) {
    int lim = min(n, m);
    ll ans = 0;
    for (int l = 1, r; l <= lim; l = r + 1) {
        ll q = n / l;
        ll p = m / l;
        r = min(n / q, m / p);
        ans += (pref[r] - pref[l - 1]) * p * q;
    }
    return ans;
}

// Reuse phi[] from sieve() above (set N = max(A[i]) + 5)
// Coprime pairs (with mu) OR sum of gcd(i, j) (with phi)   i<=n  j<=n and i<j 
// Time: O(max(frq)*log(max(frq)))
int frq[N];
ll solve_array(const vector<int>& a) {
    int mx = 0;
    for (int x : a) {
        frq[x]++;
        mx = max(mx, x);
    }
    ll ans = 0;
    for (int d = 1; d <= mx; d++) {
        ll cnt = 0;
        for (int m = d; m <= mx; m += d) {
            cnt += frq[m];
        }
        // Use cnt * cnt instead for all ordered pairs (1 <= i, j <= n) same with nCx) if you want to chose x pair
        ans += 1LL * phi[d] * (cnt * (cnt - 1) / 2);
    }
    // Clean up frq for multiple test cases
    for (int x : a) frq[x] = 0;
    return ans;
}