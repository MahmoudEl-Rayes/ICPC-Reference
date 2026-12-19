// ============================================================================
// Minimum Elements to Form Sum (Bounded Knapsack with Binary Splitting)
// ============================================================================
// When to use:
//   - Given an array of non-negative integers `v` and maximum target `max_sum`,
//     compute `dp[s]` = minimum number of elements from `v` summing to `s`
//     for every `s` in [0 .. max_sum] (or INF if unreachable).
//   - Especially fast when sum(v[i]) <= S (e.g. component sizes of a graph):
//     at most O(sqrt(S)) distinct values exist, so binary splitting runs in
//     O(max_sum * sqrt(S)) instead of O(max_sum * N).
//
// Complexities (W = max_sum, S = sum of array values, N = |v|):
//   - minElementsToSum: O(N log N + W * sqrt(S))
//   - Space:            O(W + N)
//
// Indexing & Traps:
//   - `dp[0] = 0` (empty subset). Unreachable sums have `dp[s] == INF`.
//   - Always guard `dp[sum - bundle_sum] != INF` before adding `bundle_elements`
//     to avoid INF overflow.
//   - Elements <= 0 or > max_sum are skipped: 0-valued elements can never
//     reduce the minimum element count (if non-empty subset is required for
//     sum 0, handle zeros separately).
//   - Capping frequency `f = min(cnt, max_sum / sz)` guarantees `cost * sz`
//     never overflows 32-bit int and stays <= max_sum.
// ============================================================================

const int INF = 0x3f3f3f3f; // UPDATE: safe infinity (> max possible |v|, < INT_MAX / 2)

// Problem: For every sum s in [0 .. max_sum], find the minimum number of
//          elements from `v` whose sum equals s (INF if impossible).
// Idea: Group equal values into frequencies via a map, cap each frequency at
//       `max_sum / sz`, and split into power-of-two bundles (size `cost`,
//       sum `cost * sz`, element cost `cost`). Run 0/1 min-knapsack backwards.
// Traps: Returns {} if max_sum < 0. Skips values <= 0 or > max_sum. Uses ll
//        for the power-of-two base so `base <<= 1` cannot overflow 32-bit int.
// Complexity: Time O(N log N + max_sum * sqrt(S)), Space O(max_sum + N).
vector<int> minElementsToSum(const vector<int> &v, int max_sum) {
    if (max_sum < 0) return {};

    map<int, int> frq;
    for (int val : v) {
        if (val > 0 && val <= max_sum) frq[val]++;
    }

    vector<int> dp(max_sum + 1, INF);
    dp[0] = 0; // Base case: 0 elements needed to form sum 0

    for (auto &kv : frq) {
        int sz = kv.first;
        int f = min(kv.second, max_sum / sz);

        for (ll base = 1; f > 0; base <<= 1) {
            int cost = (int)min(base, (ll)f);
            f -= cost;

            int bundle_sum = cost * sz; // Safe: cost * sz <= max_sum
            int bundle_elements = cost;

            // Standard 0/1 Knapsack: loop backwards to use each bundle at most once
            for (int sum = max_sum; sum >= bundle_sum; sum--) {
                if (dp[sum - bundle_sum] != INF) {
                    dp[sum] = min(dp[sum], dp[sum - bundle_sum] + bundle_elements);
                }
            }
        }
    }

    return dp;
}

int main() {
    vector<int> a = {1, 1, 1, 2, 2, 5};
    int max_sum = 10;
    vector<int> dp = minElementsToSum(a, max_sum);

    for (int target : {0, 4, 7, 10}) {
        if (target >= 0 && target <= max_sum && dp[target] != INF) {
            cout << "Min elements for " << target << ": " << dp[target] << "\n";
        } else {
            cout << "Impossible to form " << target << "\n";
        }
    }
    return 0;
}
