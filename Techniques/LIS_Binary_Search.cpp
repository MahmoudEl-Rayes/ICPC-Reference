// ============================================================================
// Longest Increasing Subsequence (Patience Sorting / Binary Search + Recovery)
// ============================================================================
// When to use:
//   - Find length and exact 0-based indices of an LIS (strictly increasing or
//     non-decreasing) in O(N log N).
//   - Classic reductions:
//       1. LDS (Longest Decreasing Subsequence): negate `v[i] = -v[i]` (watch
//          LLONG_MIN) or reverse `v` and run LIS.
//       2. Dilworth's Theorem (min chains to partition an array):
//            - Min STRICTLY DECREASING subsequences = len(NON-DECREASING LIS)
//            - Min NON-INCREASING subsequences      = len(STRICTLY INCR. LIS)
//       3. Russian Doll Envelopes / 2D LIS `(W, H)` with `W1 < W2 && H1 < H2`:
//            Sort W ascending, tie-break H DESCENDING, then run STRICT LIS on H.
//       4. Max Non-Overlapping Bridges `(North, South)`:
//            Same sort (North asc, South desc) + STRICT LIS on South.
//   - For max-weight LIS or counting LIS ways, use `LIS_Segment_Tree.cpp` or
//     `Counting_LIS_Subsequences.cpp`.
//
// Complexities (N = array size):
//   - getLIS: O(N log N) time, O(N) space
//
// Indexing & Traps:
//   - Returns 0-based indices of one valid LIS (empty vector if `v` is empty).
//   - `non_decreasing = false` -> strictly increasing (`<`, `lower_bound`).
//   - `non_decreasing = true`  -> non-decreasing (`<=`, `upper_bound`).
//   - Uses `ll` elements so large/negative values up to 10^18 work directly.
//   - Do NOT inspect `ans` itself as the LIS values; `ans` stores minimum
//     possible tails, so always reconstruct via `parent` + `ans_idx`.
// ============================================================================

// Problem: Find the 0-based indices of a Longest Increasing (or Non-Decreasing)
//          Subsequence of `v`.
// Idea: Maintain `ans[k]` = smallest tail value of an increasing subsequence of
//       length `k + 1`, `ans_idx[k]` = its original index in `v`, and
//       `parent[i]` = predecessor index of element `i`. Extend when `v[i]`
//       beats `ans.back()`, else binary search (`lower_bound` for strict,
//       `upper_bound` for non-decreasing) and update `ans[idx]`, `ans_idx[idx]`,
//       and `parent[i] = ans_idx[idx - 1]`. Backtrack from `ans_idx.back()`.
// Traps: Guard `n == 0` before accessing `ans_idx.back()`. `ans` is NOT a valid
//        subsequence in general; always reconstruct using `parent`.
// Complexity: Time O(N log N), Space O(N).
vector<int> getLIS(const vector<ll> &v, bool non_decreasing = false) {
    int n = (int)v.size();
    if (n == 0) return {};

    vector<ll> ans;             // Minimum tail value for each length (k + 1)
    vector<int> ans_idx;        // Original index of each tail in `ans`
    vector<int> parent(n, -1);  // Predecessor index for path reconstruction

    for (int cnt = 0; cnt < n; ++cnt) {
        ll x = v[cnt];
        bool can_extend = ans.empty()
            || (non_decreasing ? (x >= ans.back()) : (x > ans.back()));

        if (can_extend) {
            if (!ans_idx.empty()) parent[cnt] = ans_idx.back();
            ans.push_back(x);
            ans_idx.push_back(cnt);
        } else {
            int idx = non_decreasing
                ? (int)(upper_bound(ans.begin(), ans.end(), x) - ans.begin())
                : (int)(lower_bound(ans.begin(), ans.end(), x) - ans.begin());
            ans[idx] = x;
            ans_idx[idx] = cnt;
            if (idx > 0) parent[cnt] = ans_idx[idx - 1];
        }
    }

    vector<int> lis_idx;
    int curr = ans_idx.back();
    while (curr != -1) {
        lis_idx.push_back(curr);
        curr = parent[curr];
    }
    reverse(lis_idx.begin(), lis_idx.end());
    return lis_idx;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    vector<ll> v = {3, 1, 2, 2, 5, 4};
    vector<int> strict_idx = getLIS(v, false);
    vector<int> nondec_idx = getLIS(v, true);

    cout << strict_idx.size() << ":";
    for (int id : strict_idx) cout << " " << v[id];
    cout << "\n";

    cout << nondec_idx.size() << ":";
    for (int id : nondec_idx) cout << " " << v[id];
    cout << "\n";

    return 0;
}
