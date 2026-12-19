// ============================================================================
// Bitset Subset Sum / Bounded Knapsack (Binary Split + Word-Level DP)
// ============================================================================
// When to use:
//   - Subset sum reachability (exact target or max reachable <= target_sum)
//     when sum(v[i]) <= 1e6 or target_sum <= 1e6 and N <= 2e5.
//   - Combining duplicate compression (binary splitting) with bitset DP gives
//     O(W * sqrt(S) / 64) time, easily passing W, S <= 1e6 in < 50ms.
//   - Size-bucketed bitset dispatch avoids paying O(MAXW / 64) per testcase
//     when sum(target_sum) is bounded across many small testcases.
//
// Complexities (W = target_sum, S = sum of distinct/all weights, N = |v|):
//   - bitsetKnapsack: O(N log N + W * sqrt(S) / 64)
//   - Space:          O(MAXW / 8 + N) bytes (static bitsets avoid stack overflow)
//
// Indexing & Traps:
//   - Update MAXW to the maximum queryable target_sum; valid bit indices are
//     [0..target_sum] so bitset size is strictly > target_sum (MAXW + 1).
//   - Returns -1 if target_sum < 0 or target_sum > MAXW (capacity guard).
//   - Items with x <= 0 or x > target_sum are skipped (0 never adds new
//     reachable sums since sum 0 is always reachable; negatives are invalid).
//   - Frequency f is capped at target_sum / x so bundle weight take * x never
//     overflows 32-bit int and always satisfies 1 <= weight <= target_sum.
// ============================================================================

const int MAXW = 1000005; // UPDATE: maximum target sum supported (bitset size = MAXW + 1)

// Problem: Given non-negative item weights `v` and capacity `target_sum`,
//          find the maximum reachable subset sum <= target_sum.
// Idea: Count identical weights in a map, cap each count at target_sum / x,
//       and binary-split into O(log f) bundles. Run bitset shift-OR DP
//       `dp |= (dp << weight)` using the smallest bitset bucket > target_sum.
// Traps: Exact reachability is `bitsetKnapsack(v, target) == target`. Returns
//        -1 if target_sum < 0 or target_sum > MAXW. Uses static bitsets with
//        explicit reset() for multi-testcase safety and zero stack bloat.
// Complexity: Time O(N log N + W * sqrt(S) / 64), Space O(MAXW / 8 + N).
int bitsetKnapsack(const vector<int> &v, int target_sum) {
    if (target_sum < 0 || target_sum > MAXW) return -1;
    if (target_sum == 0 || v.empty()) return 0;

    // 1. Frequency Map (ignore non-positive or > target_sum weights)
    map<int, int> frq;
    for (int x : v) {
        if (x > 0 && x <= target_sum) frq[x]++;
    }

    // 2. Binary Splitting: compress identical items into O(log F) bundles
    vector<int> cur;
    for (auto &kv : frq) {
        int x = kv.first;
        int f = min(kv.second, target_sum / x);
        for (ll need = 1; f > 0; need <<= 1) {
            int take = (int)min(need, (ll)f);
            cur.push_back(take * x); // Safe: take * x <= target_sum <= MAXW
            f -= take;
        }
    }

    // 3. Bucketed Bitset DP (strictly avoids O(MAXW / 64) on small queries)
    #define RUN_BS(SZ) do { \
        static bitset<(SZ)> dp; \
        dp.reset(); \
        dp[0] = 1; \
        for (int weight : cur) dp |= (dp << weight); \
        for (int i = target_sum; i >= 0; i--) if (dp[i]) return i; \
        return 0; \
    } while (0)

    if (target_sum < 1024 && 1024 <= MAXW + 1) RUN_BS(1024);
    if (target_sum < 8192 && 8192 <= MAXW + 1) RUN_BS(8192);
    if (target_sum < 65536 && 65536 <= MAXW + 1) RUN_BS(65536);
    if (target_sum < 262144 && 262144 <= MAXW + 1) RUN_BS(262144);
    RUN_BS(MAXW + 1);

    #undef RUN_BS
}

int main() {
    vector<int> items = {3, 3, 3, 5, 7};
    int target = 14;
    int max_reachable = bitsetKnapsack(items, target);

    cout << "Target " << target << " -> max reachable: " << max_reachable
         << " (exact: " << (max_reachable == target ? "YES" : "NO") << ")\n";

    target = 15;
    max_reachable = bitsetKnapsack(items, target);
    cout << "Target " << target << " -> max reachable: " << max_reachable
         << " (exact: " << (max_reachable == target ? "YES" : "NO") << ")\n";
    return 0;
}
