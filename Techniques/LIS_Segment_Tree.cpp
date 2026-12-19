// ============================================================================
// Maximum Weight Increasing Subsequence (Coordinate Compression + SegTree LIS)
// ============================================================================
// When to use:
//   - Each element `a[i]` has a weight `w[i]` and you want the maximum total
//     weight of a strictly increasing (or non-decreasing) subsequence.
//   - Binary-search patience sorting cannot handle arbitrary weights; querying
//     prefix maximums over compressed value ranks solves it in O(N log N).
//   - Passing `w = {1, 1, ..., 1}` computes standard LIS length.
//
// Complexities (N = array size, U = number of distinct values <= N):
//   - SegTreeLIS::init / clear:   O(U)
//   - SegTreeLIS::update / query: O(log U)
//   - get_max_weight_lis:         O(N log N) time, O(N) space
//
// Indexing & Traps:
//   - Compressed ranks are 0-based in `[0, unique_count - 1]`.
//   - `non_decreasing = false` queries `[0, comp_idx - 1]` (strict `<`).
//   - `non_decreasing = true`  queries `[0, comp_idx]` (non-decreasing `<=`).
//   - Allows the empty subsequence (returns 0 if `a` is empty or all weights
//     <= 0). If a non-empty subsequence is required with all negative weights,
//     initialize `tree` and `global_max` to `-INF` and clamp `best_previous`
//     with `max(0LL, ...)`.
//   - Handles negative and large `ll` values via coordinate compression.
//   - Call `clear()` on `SegTreeLIS` to reuse across testcases.
// ============================================================================

// Problem: Point chmax and range maximum query over compressed value ranks
//          `[0, n - 1]`.
// Idea: 1-based binary segment tree storing the best subsequence weight ending
//       at each rank. Leaf updates take `max(tree[node], val)` so duplicate
//       values keep the highest achievable weight.
// Traps: Guard `n <= 0` and out-of-range `idx` / `l > r` so empty inputs never
//        access `tree[1]`.
// Complexity: Time O(log U) per update/query, Space O(U).
struct SegTreeLIS {
    int n;
    vector<ll> tree;

    SegTreeLIS(int unique_count = 0) {
        init(unique_count);
    }

    void init(int unique_count) {
        n = unique_count;
        tree.assign(4 * n + 5, 0LL);
    }

    void clear() {
        fill(tree.begin(), tree.end(), 0LL);
    }

    void update(int node, int start, int end, int idx, ll val) {
        if (start == end) {
            tree[node] = max(tree[node], val);
            return;
        }
        int mid = start + (end - start) / 2;
        if (idx <= mid) update(2 * node, start, mid, idx, val);
        else update(2 * node + 1, mid + 1, end, idx, val);
        tree[node] = max(tree[2 * node], tree[2 * node + 1]);
    }

    ll query(int node, int start, int end, int l, int r) const {
        if (l > end || r < start || l > r) return 0LL;
        if (l <= start && end <= r) return tree[node];
        int mid = start + (end - start) / 2;
        ll left_ans = query(2 * node, start, mid, l, r);
        ll right_ans = query(2 * node + 1, mid + 1, end, l, r);
        return max(left_ans, right_ans);
    }
};

// Problem: Return the maximum total weight of an increasing (or non-decreasing)
//          subsequence of `a` with element weights `w`.
// Idea: Coordinate-compress `a` into `[0, U - 1]`. Sweep left-to-right: query
//       the best weight ending at a smaller rank (`<` or `<=`), add `w[i]`,
//       update the global max, and chmax the leaf at `comp_idx`.
// Traps: Returns 0 if `a` is empty. Ensure total weight sum fits in `ll`.
// Complexity: Time O(N log N), Space O(N).
ll get_max_weight_lis(const vector<ll> &a, const vector<ll> &w,
                      bool non_decreasing = false) {
    if (a.empty()) return 0;

    int n = (int)a.size();
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int unique_count = (int)vals.size();

    SegTreeLIS st(unique_count);
    ll global_max = 0;

    for (int i = 0; i < n; i++) {
        int comp_idx = (int)(lower_bound(vals.begin(), vals.end(), a[i]) - vals.begin());

        ll best_previous = 0;
        int qr = non_decreasing ? comp_idx : (comp_idx - 1);
        if (qr >= 0) {
            best_previous = st.query(1, 0, unique_count - 1, 0, qr);
        }

        ll current_weight = best_previous + w[i];
        global_max = max(global_max, current_weight);
        st.update(1, 0, unique_count - 1, comp_idx, current_weight);
    }

    return global_max;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    vector<ll> a = {3, 1, 2};
    vector<ll> w = {10, 1, 1};
    cout << get_max_weight_lis(a, w) << "\n"; // 10 (subsequence [3])

    return 0;
}
