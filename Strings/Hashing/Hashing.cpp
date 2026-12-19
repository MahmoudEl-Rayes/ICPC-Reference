// ============================================================================
// Fixed-Mod Double Rolling Hash (1D Strings)
// ============================================================================
// When to use:
//   - Fast, minimal O(1) substring equality / palindrome / LCP queries when
//     anti-hack randomization is not needed (ICPC / non-hackable judges).
//   - On Codeforces or hackable judges, prefer `Hashing_AntiCollision.cpp`.
//
// Complexities (N = |s|):
//   - Build:            O(N)
//   - get1 / get2 / get: O(1)
//   - Space:            O(N) per Hash instance
//
// Indexing & Traps:
//   - 1-based inclusive queries: 1 <= l <= r <= n.
//   - `base1 = 123` only exceeds lowercase 'a'..'z' (<= 122); raise above 255
//     if string contains uppercase/symbols > 122.
//   - Fixed mods/bases can be hacked on Codeforces.
// ============================================================================

struct Hash {
    const int MOD1 = 1000'000'123; // UPDATE: prime mod 1
    const int MOD2 = 1000'000'321; // UPDATE: prime mod 2
    const int base1 = 123;         // UPDATE: raise > 255 for full ASCII
    const int base2 = 321;         // UPDATE: base 2

    vector<int> pref1, pref2;
    vector<int> p1, p2;
    Hash(const string &s) {
        int n(s.size());
        pref1 = pref2 = {0};
        p1 = p2 = {1};
        for (int idx(1); idx <= n; ++idx) {
            pref1.push_back((((1LL * pref1.back() * base1) % MOD1) + s[idx - 1]) % MOD1),
                    pref2.push_back((((1LL * pref2.back() * base2) % MOD2) + s[idx - 1]) % MOD2);
            p1.push_back((1LL * p1.back() * base1) % MOD1);
            p2.push_back((1LL * p2.back() * base2) % MOD2);
        }
    }
    int get1(int l, int r) {
        int h(pref1[r] - (1LL * pref1[l - 1] * p1[r - l + 1] % MOD1));
        if (h < 0) h += MOD1;
        return h;
    }
    int get2(int l, int r) {
        int h(pref2[r] - (1LL * pref2[l - 1] * p2[r - l + 1] % MOD2));
        if (h < 0) h += MOD2;
        return h;
    }
    ll get(int l, int r) {
        return (1LL * get1(l, r) << 32) | get2(l, r);
    }
};

int main() {
    string s = "abacaba";
    Hash h(s);
    // 1-based inclusive: s[1..3] = "aba", s[5..7] = "aba"
    if (h.get(1, 3) == h.get(5, 7)) cout << "Match!\n";
    return 0;
}
