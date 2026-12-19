// ============================================================================
// Anti-Collision Double Rolling Hash (Randomized Primes & Bases)
// ============================================================================
// When to use:
//   - Default 1D rolling hash for Codeforces / hackable judges (substring
//     equality, binary-search LCP, palindromes, distinct substrings).
//   - Shares global power arrays `p1`, `p2` across all `Hash` instances.
//
// Complexities (N = |s|, MAXLEN = max precomputed length):
//   - Global pre():      O(MAXLEN) [runs automatically once on first Hash]
//   - Hash(s) build:     O(N)
//   - get / get_0_based: O(1)
//   - Space:             O(MAXLEN) global + O(N) per string
//
// Indexing & Traps:
//   - `get(l, r)` is 1-based inclusive [1..n]; `get_0_based(l, r)` is [0..n-1].
//   - MAXLEN MUST be > max string length (else OOB RE in `p1`/`p2`).
//   - Random mods/bases differ across runs: never cache hashes offline.
// ============================================================================

mt19937_64 rng(chrono::steady_clock::now().time_since_epoch().count());
#define getrand(l, r) uniform_int_distribution<ll>(l, r)(rng)

const int MAXLEN = 1e6 + 5; // UPDATE: > max string length
int p1[MAXLEN], p2[MAXLEN];
int mod1, mod2, base1, base2;
bool is_precomputed = false;

bool is_prime(int x) {
    if (x < 2) return false;
    for (int i = 2; i <= x / i; ++i)
        if (x % i == 0) return false;
    return true;
}

void pre() {
    if (is_precomputed) return;

    mod1 = getrand(100000000, 2000000000);
    while (!is_prime(mod1)) --mod1;

    mod2 = getrand(100000000, 2000000000);
    while (mod1 == mod2 or !is_prime(mod2)) --mod2;

    base1 = getrand(300, 2000); // UPDATE: raise if hashing values > 255
    base2 = getrand(300, 2000);
    while (base1 == base2) base2 = getrand(300, 2000);

    p1[0] = p2[0] = 1;
    for (int i = 1; i < MAXLEN; ++i) {
        p1[i] = (1LL * p1[i - 1] * base1) % mod1;
        p2[i] = (1LL * p2[i - 1] * base2) % mod2;
    }
    is_precomputed = true;
}

struct Hash {
    vector<int> pref1, pref2;

    Hash(const string& s) {
        if (!is_precomputed) pre();
        int n = s.size();
        pref1.assign(n + 1, 0);
        pref2.assign(n + 1, 0);

        for (int i = 1; i <= n; ++i) {
            pref1[i] = ((1LL * pref1[i - 1] * base1) + s[i - 1]) % mod1;
            pref2[i] = ((1LL * pref2[i - 1] * base2) + s[i - 1]) % mod2;
        }
    }

    // 1-based inclusive (1 <= l <= r <= n)
    int get1(int l, int r) {
        int h = pref1[r] - (1LL * pref1[l - 1] * p1[r - l + 1] % mod1);
        if (h < 0) h += mod1;
        return h;
    }

    int get2(int l, int r) {
        int h = pref2[r] - (1LL * pref2[l - 1] * p2[r - l + 1] % mod2);
        if (h < 0) h += mod2;
        return h;
    }

    ll get(int l, int r) {
        return (1LL * get1(l, r) << 32) | get2(l, r);
    }

    // 0-based inclusive (0 <= l <= r < n)
    ll get_0_based(int l, int r) {
        return get(l + 1, r + 1);
    }
};

int main() {
    string s = "abacaba";
    Hash h(s);
    ll h1 = h.get_0_based(0, 2); // "aba"
    ll h2 = h.get_0_based(4, 6); // "aba"
    if (h1 == h2) cout << "Match!\n";
    return 0;
}
