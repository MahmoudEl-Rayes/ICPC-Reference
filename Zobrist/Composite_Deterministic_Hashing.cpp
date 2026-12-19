// ============================================================================
// Composite Deterministic Hashing (Multi-Operation Range Signature)
// ============================================================================
// When to use:
//   - Deterministic (zero RNG) order-independent range multiset equality and
//     1..K permutation verification by combining 6 independent invariants:
//     SUM (mod MOD1), non-zero PROD (mod MOD2), zero-mod count, XOR, OR, AND.
//   - Useful when deterministic behavior is desired; for adversarial / hackable
//     judges (e.g., Codeforces), prefer `Zobrist_Hashing.cpp` or
//     `Polynomial_Multiset_Hashing.cpp` since deterministic invariants can in
//     principle be attacked offline.
//
// Complexities (N = array size, BITS = 31 by default; keep N * BITS <= 5e7):
//   - build:              O(N * BITS)
//   - get_signature:      O(BITS + log MOD2)
//   - are_equal_multisets / is_permutation: O(BITS + log MOD2)
//   - Space:              O(N * BITS)
//
// Indexing & Traps:
//   - Input vector `a` is 0-based; all range queries [l, r] are 1-based [1..n].
//   - Elements with `val % MOD2 == 0` (including `val == 0` and multiples of
//     MOD2) are counted in `pref_zero` and contribute `* 1` to `pref_prod`, so
//     modular inverse NEVER divides by 0 and non-zero products stay intact.
//   - `BITS = 31` tracks bits [0..30] (exact for [0, 2^31 - 1]); set `BITS = 64`
//     for full 64-bit / negative `ll` bitwise OR/AND precision.
// ============================================================================

using ull = unsigned long long;

// Problem: Compute deterministic multi-operation range signatures (SUM, PROD,
//          zero-mod count, XOR, OR, AND) for O(BITS) multiset equality and
//          1..K permutation checks.
// Idea: Prefix sum (mod MOD1), prefix invertible product (mod MOD2) with
//       separate zero-mod counter, prefix XOR, and per-bit prefix frequencies
//       to reconstruct range OR (`cnt > 0`) and range AND (`cnt == len`).
// Traps:
//   - All query indices are 1-based inclusive [1..n].
//   - Negative values are normalized cleanly into [0, MOD - 1] for SUM/PROD
//     and cast to `ull` for bitwise XOR/OR/AND (zero signed shift UB).
//   - Empty ranges (`l > r`): two empty ranges are equal multisets,
//     `is_permutation` returns false, `get_signature` returns the identity.
//   - Call `clear()` between test cases if releasing memory early.
// Complexity: Build O(N * BITS), Query O(BITS + log MOD2), Space O(N * BITS).
struct MultiOpSignature {
    static const ll MOD1 = 1000000007LL; // UPDATE: prime mod 1 for sum
    static const ll MOD2 = 998244353LL;  // UPDATE: prime mod 2 for product
    static const int BITS = 31;          // UPDATE: 31 for [0, 2^31-1]; 64 for full ll

    struct Signature {
        ll sum = 0;
        ll prod = 1;
        int zero_cnt = 0;
        ull xor_val = 0;
        ull or_val = 0;
        ull and_val = 0;

        bool operator==(const Signature& o) const {
            return sum == o.sum && prod == o.prod && zero_cnt == o.zero_cnt &&
                   xor_val == o.xor_val && or_val == o.or_val && and_val == o.and_val;
        }
    };

    int n = 0;
    vector<ll> pref_sum;
    vector<ll> pref_prod;
    vector<int> pref_zero;
    vector<ull> pref_xor;
    vector<array<int, BITS>> pref_bit_cnt;
    vector<Signature> perm_target; // Precomputed signatures for 1..k permutations

    static ll power(ll base, ll exp, ll mod) {
        ll res = 1;
        base %= mod;
        if (base < 0) base += mod;
        while (exp > 0) {
            if (exp & 1) res = (res * base) % mod;
            base = (base * base) % mod;
            exp >>= 1;
        }
        return res;
    }

    static ll mod_inverse(ll val, ll mod) {
        return power(val, mod - 2, mod);
    }

    void build(const vector<ll>& a) {
        n = (int)a.size();
        pref_sum.assign(n + 1, 0);
        pref_prod.assign(n + 1, 1);
        pref_zero.assign(n + 1, 0);
        pref_xor.assign(n + 1, 0);
        pref_bit_cnt.assign(n + 1, array<int, BITS>{});
        perm_target.assign(n + 1, Signature{});

        for (int i = 1; i <= n; ++i) {
            ll val = a[i - 1];
            ull uval = (ull)val;

            // 1. Prefix SUM (mod MOD1), normalized to [0, MOD1 - 1]
            ll s_val = val % MOD1;
            if (s_val < 0) s_val += MOD1;
            pref_sum[i] = pref_sum[i - 1] + s_val;
            if (pref_sum[i] >= MOD1) pref_sum[i] -= MOD1;

            // 2. Prefix PROD (mod MOD2) + zero-mod count so pref_prod stays invertible
            ll m_val = val % MOD2;
            if (m_val < 0) m_val += MOD2;
            if (m_val == 0) {
                pref_prod[i] = pref_prod[i - 1];
                pref_zero[i] = pref_zero[i - 1] + 1;
            } else {
                pref_prod[i] = (pref_prod[i - 1] * m_val) % MOD2;
                pref_zero[i] = pref_zero[i - 1];
            }

            // 3. Prefix XOR (unsigned 64-bit)
            pref_xor[i] = pref_xor[i - 1] ^ uval;

            // 4. Prefix bit frequencies for OR / AND
            for (int b = 0; b < BITS; ++b) {
                pref_bit_cnt[i][b] = pref_bit_cnt[i - 1][b] + (int)((uval >> b) & 1ULL);
            }
        }

        // Precompute ideal signatures for permutations {1, 2, ..., k}
        Signature cur;
        array<int, BITS> bit_counts{};
        for (int k = 1; k <= n; ++k) {
            cur.sum = (cur.sum + k) % MOD1;
            ll km = k % MOD2;
            if (km == 0) {
                cur.zero_cnt++;
            } else {
                cur.prod = (cur.prod * km) % MOD2;
            }
            cur.xor_val ^= (ull)k;

            cur.or_val = 0;
            cur.and_val = 0;
            for (int b = 0; b < BITS; ++b) {
                bit_counts[b] += (int)(((ull)k >> b) & 1ULL);
                if (bit_counts[b] > 0) cur.or_val |= (1ULL << b);
                if (bit_counts[b] == k) cur.and_val |= (1ULL << b);
            }
            perm_target[k] = cur;
        }
    }

    // 1-based inclusive [l, r] signature
    Signature get_signature(int l, int r) const {
        int len = r - l + 1;
        Signature sig;

        sig.sum = pref_sum[r] - pref_sum[l - 1];
        if (sig.sum < 0) sig.sum += MOD1;
        sig.prod = (pref_prod[r] * mod_inverse(pref_prod[l - 1], MOD2)) % MOD2;
        sig.zero_cnt = pref_zero[r] - pref_zero[l - 1];
        sig.xor_val = pref_xor[r] ^ pref_xor[l - 1];

        sig.or_val = 0;
        sig.and_val = 0;
        for (int b = 0; b < BITS; ++b) {
            int cnt = pref_bit_cnt[r][b] - pref_bit_cnt[l - 1][b];
            if (cnt > 0) sig.or_val |= (1ULL << b);     // At least one bit set
            if (cnt == len) sig.and_val |= (1ULL << b); // All elements have bit set
        }
        return sig;
    }

    // 1-based inclusive: do [l1, r1] and [l2, r2] share the exact same multiset?
    bool are_equal_multisets(int l1, int r1, int l2, int r2) const {
        if ((r1 - l1) != (r2 - l2)) return false;
        return get_signature(l1, r1) == get_signature(l2, r2);
    }

    // 1-based inclusive: is [l, r] a permutation of {1, ..., r - l + 1}?
    bool is_permutation(int l, int r) const {
        return get_signature(l, r) == perm_target[r - l + 1];
    }

    // Reset internal states between test cases
    void clear() {
        n = 0;
        pref_sum.clear();
        pref_prod.clear();
        pref_zero.clear();
        pref_xor.clear();
        pref_bit_cnt.clear();
        perm_target.clear();
    }
};

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // 1-indexed:      1  2  3  4  5  6
    vector<ll> arr = { 3, 1, 2, 2, 3, 1 };

    MultiOpSignature ms;
    ms.build(arr);

    cout << "[1..3] same multiset as [4..6]? "
         << (ms.are_equal_multisets(1, 3, 4, 6) ? "YES" : "NO") << "\n"; // YES
    cout << "[1..3] is permutation of 1..3?  "
         << (ms.is_permutation(1, 3) ? "YES" : "NO") << "\n";            // YES
    cout << "[2..4] is permutation of 1..3?  "
         << (ms.is_permutation(2, 4) ? "YES" : "NO") << "\n";            // NO

    ms.clear();
    return 0;
}
