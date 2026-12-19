// ============================================================================
// Square Root Decomposition on Bits (Meet-in-the-Middle Online Submask Sum)
// ============================================================================
// When to use:
//   - Online point updates `a[X] += val` interleaved with online submask sum
//     queries `sum_{Y submask of X} a[Y]` for K-bit masks (`0 <= X < 2^K`).
//   - Static SOS DP cannot handle interleaved updates; naive update/query is
//     O(2^K). Splitting K bits into `HIGH_BITS + LOW_BITS` balances both to
//     O(2^(K/2)) per operation (e.g., K = 16 -> 256 ops; K = 20 -> 1024 ops).
//   - Variant (Online Supermask Sum `sum_{Y supermask of X} a[Y]`):
//       In `add`: iterate SUBMASKS of `H` (`dp[sub][L] += val`).
//       In `query`: iterate SUPERMASKS of `L` (`invL = L ^ LOW_MASK`).
//
// Complexities (K = HIGH_BITS + LOW_BITS):
//   - add(x, val): O(2^popcount(HIGH_MASK ^ H)) <= O(2^HIGH_BITS)
//   - query(x):    O(2^popcount(L))             <= O(2^LOW_BITS)
//   - clear():     O(2^K)
//   - Space:       O(2^K) (`dp[2^HIGH_BITS][2^LOW_BITS]`)
//
// Indexing & Traps:
//   - Valid masks `x` are in `[0, MAX_VAL - 1]` where `MAX_VAL = 2^K`.
//     Out-of-bounds `x < 0 || x >= MAX_VAL` is safely ignored / returns 0.
//   - Keep `HIGH_BITS + LOW_BITS <= 20` (for K = 20, `dp` is 8 MB and ops
//     take <= 1024 steps; for K = 16, `dp` is 512 KB and ops take <= 256 steps).
//   - Call `clear()` between test cases to reset `dp` to 0.
// ============================================================================

const int LOW_BITS = 8;                      // UPDATE: lower half bit width
const int HIGH_BITS = 8;                     // UPDATE: upper half bit width
const int LOW_SZ = 1 << LOW_BITS;            // 2^LOW_BITS
const int HIGH_SZ = 1 << HIGH_BITS;          // 2^HIGH_BITS
const int LOW_MASK = LOW_SZ - 1;
const int HIGH_MASK = HIGH_SZ - 1;
const int MAX_VAL = 1 << (LOW_BITS + HIGH_BITS); // Valid x in [0, MAX_VAL - 1]

// dp[high][low] = sum of all added values at masks (H, L) such that
// H is a submask of `high` AND L == `low`.
ll dp[HIGH_SZ][LOW_SZ];

// Problem: Reset the DP table between test cases.
// Idea: Zero all `HIGH_SZ * LOW_SZ` entries of `dp`.
// Traps: Must be called before each test case in multi-testcase problems.
// Complexity: Time O(2^K), Space O(1).
inline void clear_mitm() {
    memset(dp, 0, sizeof(dp));
}

// Problem: Online point update `a[x] += val` for a K-bit mask `x`.
// Idea: Split `x` into `(H, L)`. Push `val` into `dp[supH][L]` for every
//       HIGH_BITS supermask `supH` of `H` (enumerated as `H | sub` over all
//       submasks `sub` of `H ^ HIGH_MASK`, including `sub == 0`).
// Traps: Guards `x < 0 || x >= MAX_VAL`. `val` may be negative (deletions).
// Complexity: Time O(2^(HIGH_BITS - popcount(H))) <= O(2^HIGH_BITS), Space O(1).
inline void add(int x, ll val) {
    int H = x >> LOW_BITS;
    int L = x & LOW_MASK;
    int invH = H ^ HIGH_MASK;
    for (int sub = invH; ; sub = (sub - 1) & invH) {
        dp[H | sub][L] += val;
        if (sub == 0) break;
    }
}

// Problem: Online query for `sum_{y submask of x} a[y]`.
// Idea: `dp[H][subL]` already aggregates all added high-bit submasks of `H`
//       with exact low bits `subL`. Sum `dp[H][subL]` over every submask
//       `subL` of `L` (including `subL == 0`).
// Traps: Valid `x` lies in `[0, MAX_VAL - 1]`.
// Complexity: Time O(2^popcount(L)) <= O(2^LOW_BITS), Space O(1).
inline ll query(int x) {
    int H = x >> LOW_BITS;
    int L = x & LOW_MASK;
    ll ans = 0;
    for (int sub = L; ; sub = (sub - 1) & L) {
        ans += dp[H][sub];
        if (sub == 0) break;
    }
    return ans;
}

int main() {
    clear_mitm();

    add(5, 10); // 5 = 00000101_2
    add(2, 20); // 2 = 00000010_2

    // Query 7 (00000111_2): both 5 and 2 are submasks -> 30
    cout << "query(7): " << query(7) << "\n";
    // Query 6 (00000110_2): 2 is a submask, 5 is not -> 20
    cout << "query(6): " << query(6) << "\n";
    return 0;
}
