// ============================================================================
// Add-Remove Subset Sum DP (Online 0/1 Knapsack Rollback)
// ============================================================================
// When to use:
//   - Maintain the number of subsets summing to each value in [0..K] modulo MOD
//     under online insertions (+ x) and deletions (- x) of non-negative items.
//   - Typical constraints: Q * K <= 2e8 (Q queries, target sum K).
//   - If MOD is not odd or weights can be negative, use Segment Tree over time
//     (offline dynamic connectivity / D&C knapsack) instead.
//
// Complexities (K = max tracked sum):
//   - init:       O(K)
//   - addItem:    O(K)
//   - removeItem: O(K)
//   - query:      O(1)
//   - Space:      O(K)
//
// Indexing & Traps:
//   - Only remove an item x that is currently present in the multiset; removing
//     an absent item corrupts the entire DP table without warning.
//   - Zero-weight items (x == 0): adding doubles all dp[i]; removing multiplies
//     by inv2 = (MOD + 1) / 2, which requires MOD to be an ODD modulus.
//   - Weights x < 0 are ignored; weights x > K are safely ignored since they
//     cannot contribute to any sum in [0..K].
//   - Modular subtraction uses add(a, -b) with negative wrap-around guard so
//     dp[i] always stays in [0, MOD - 1].
// ============================================================================

const int MOD = 998244353; // UPDATE: problem modulus (must be odd for x == 0 removal)

int addMod(int a, int b) {
    a += b;
    if (a >= MOD) a -= MOD;
    if (a < 0) a += MOD; // Crucial for subtraction rollback
    return a;
}

// Problem: Maintain exact subset-sum counts dp[0..k] mod MOD under online
//          item insertions and deletions.
// Idea: 0/1 knapsack addition multiplies the generating polynomial by (1 + t^x)
//       via a backward loop `dp[i] += dp[i - x]`. Deletion divides by (1 + t^x)
//       via a forward loop `dp[i] -= dp[i - x]`, using already-restored states.
//       For x == 0, adding multiplies by 2 and removing multiplies by inv2.
// Traps: Never remove an item not currently in the set. Negative weights are
//        invalid and ignored; x > k does not affect [0..k]. Call init(k) for
//        multi-testcase resets.
// Complexity: Time O(K) per add/remove, O(1) per query; Space O(K).
struct AddRemoveDP {
    int k;
    vector<int> dp;

    AddRemoveDP(int _k = 0) { init(_k); }

    void init(int _k) {
        k = (_k < 0 ? 0 : _k);
        dp.assign(k + 1, 0);
        dp[0] = 1; // Base case: 1 way to form sum 0 (empty subset)
    }

    void addItem(int x) {
        if (x < 0 || x > k) return;
        if (x == 0) {
            for (int i = 0; i <= k; i++) dp[i] = addMod(dp[i], dp[i]);
            return;
        }
        // INSERT: Standard 0/1 Knapsack (loop backwards)
        for (int i = k; i >= x; i--) {
            dp[i] = addMod(dp[i], dp[i - x]);
        }
    }

    void removeItem(int x) {
        if (x < 0 || x > k) return;
        if (x == 0) {
            int inv2 = (MOD + 1) / 2; // Valid for any odd MOD
            for (int i = 0; i <= k; i++) dp[i] = (int)(1LL * dp[i] * inv2 % MOD);
            return;
        }
        // DELETE: Undo 0/1 Knapsack (loop forwards using restored dp[i - x])
        for (int i = x; i <= k; i++) {
            dp[i] = addMod(dp[i], -dp[i - x]);
        }
    }

    int query(int s) const {
        if (s < 0 || s > k) return 0;
        return dp[s];
    }
};

int main() {
    AddRemoveDP ks(10);
    ks.addItem(3);
    ks.addItem(5);
    ks.addItem(2);
    cout << "Ways for 10 ({3,5,2}): " << ks.query(10) << "\n";
    cout << "Ways for 5  ({3,5,2}): " << ks.query(5) << "\n";

    ks.addItem(0);
    cout << "Ways for 5  ({3,5,2,0}): " << ks.query(5) << "\n";

    ks.removeItem(0);
    ks.removeItem(2);
    cout << "Ways for 5  ({3,5}): " << ks.query(5) << "\n";
    cout << "Ways for 10 ({3,5}): " << ks.query(10) << "\n";
    return 0;
}
