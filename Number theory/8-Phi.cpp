ll phi(ll n) {
    ll result = n;
    for (ll i = 2; i * i <= n; i++) {
        if (n % i == 0) {
            while (n % i == 0) n /= i;
            result -= result / i;
        }
    }
    if (n > 1) result -= result / n;
    return result;
}
// 2. Linear sieve: phi[1..N-1] and primes in O(N)
const int N = 1e6 + 5;
vector<int> prime;
bitset<N> comps;
int phi[N];
void sieve() {
    phi[1] = 1;
    comps[0]=comps[1]=true;
    for (int i = 2; i < N; i++) {
        if (!comps[i]) {
            phi[i] = i - 1;
            prime.push_back(i);
        }
        for (int j = 0; j < (int)prime.size() && 1LL * prime[j] * i < N; j++) {
            int x = prime[j] * i;
            comps[x] = true;
            if (i % prime[j] == 0) {
                phi[x] = phi[i] * prime[j];
                break;
            } else {
                phi[x] = phi[i] * (prime[j] - 1);
            }
        }
    }
}
// 3. Segmented phi for [L, R] — run sieve() with N > sqrt(R) first
// res[i] = phi(L + i)
vector<ll> segmented_totient(ll L, ll R) {
    ll len = R - L + 1;
    vector<ll> res(len), rem(len);
    for (ll i = 0; i < len; i++) res[i] = rem[i] = L + i;
    for (ll p : prime) {
        if (p * p > R) break;
        ll start = max(p, ((L + p - 1) / p) * p);
        for (ll j = start; j <= R; j += p) {
            ll idx = j - L;
            res[idx] -= res[idx] / p;
            while (rem[idx] % p == 0) rem[idx] /= p;
        }
    }
    for (ll i = 0; i < len; i++)
        if (rem[i] > 1) res[i] -= res[i] / rem[i];
    return res;
}
//4 precompute phi_fact[0..N-1] in O(N) for a given mod
const int MAXN = 1e6 + 5;

vector<bool> is_prime(MAXN, true);
long long phi_fact[MAXN];

void precompute(long long mod) {
    is_prime[0] = is_prime[1] = false;
    for (int i = 2; i * i < MAXN; i++) {
        if (is_prime[i]) {
            for (int j = i * i; j < MAXN; j += i)
                is_prime[j] = false;
        }
    }

    phi_fact[0] = phi_fact[1] = 1 % mod;
    for (int i = 2; i < MAXN; i++) {
        long long mult = is_prime[i] ? (i - 1) : i;
        phi_fact[i] = (phi_fact[i - 1] * (mult % mod)) % mod;
    }
}