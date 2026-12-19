// ============================================================================
// Counting Longest Increasing Subsequences (Coordinate Compression + SegTree)
// ============================================================================
// When to use:
//   - Compute the total number of distinct-index Longest Increasing (or
//     Non-Decreasing) Subsequences modulo `MOD` in O(N log N).
//   - Also yields the exact LIS length via `global_best.len`.
//
// Complexities (N = array size, U = number of distinct values <= N):
//   - CountSegTreeLIS::init / clear:   O(U)
//   - CountSegTreeLIS::update / query: O(log U)
//   - get_lis_count:                   O(N log N) time, O(N) space
//
// Indexing & Traps:
//   - Compressed ranks are 0-based in `[0, unique_count - 1]`.
//   - CRITICAL: Check `best_prev.len == 0` (NOT `best_prev.cnt == 0`) to decide
//     when an element starts a length-1 LIS; otherwise a prefix whose true
//     count is a multiple of `MOD` wrongly resets its count from 0 to 1!
//   - Leaf updates MUST `combine(tree[node], val)` (never overwrite) because
//     equal array elements hit the same rank and accumulate ways.
//   - Counts subsequences by index positions (e.g. `[2, 2, 2]` has 3 strict
//     LIS of length 1).
//   - Call `clear()` on `CountSegTreeLIS` to reuse across testcases.
// ============================================================================

const int MOD = 1e9 + 7; // UPDATE: problem modulo (must satisfy MOD >= 1)

struct Data {
    int len;
    ll cnt;
};

// Problem: Merge two `(max_length, count_mod_MOD)` LIS states.
// Idea: Keep the strictly longer state; on equal length, sum counts mod `MOD`.
// Traps: Assumes `MOD >= 1`. Normalizes counts so `a.cnt + b.cnt` never
//        overflows `ll` even for arbitrary `int` `MOD`.
// Complexity: Time O(1), Space O(1).
Data combine(Data a, Data b) {
    if (a.len > b.len) return a;
    if (b.len > a.len) return b;
    if (a.len == 0) return {0, 0LL};
    return {a.len, (a.cnt + b.cnt) % MOD};
}

// Problem: Point merge-update and range `(max_len, ways)` query over
//          compressed value ranks `[0, n - 1]`.
// Idea: 1-based segment tree storing `Data {len, cnt}` per interval. Leaf
//       updates combine with existing data to preserve duplicate-value ways.
// Traps: Guard `n <= 0`, out-of-range `idx`, and empty `[l, r]` ranges.
// Complexity: Time O(log U) per update/query, Space O(U).
struct CountSegTreeLIS {
    int n;
    vector<Data> tree;

    CountSegTreeLIS(int unique_count = 0) {
        init(unique_count);
    }

    void init(int unique_count) {
        n = unique_count;
        tree.assign(4 * n + 5, {0, 0LL});
    }

    void clear() {
        fill(tree.begin(), tree.end(), Data{0, 0LL});
    }

    void update(int node, int start, int end, int idx, Data val) {
        if (start == end) {
            // Leaf MUST combine with existing data for duplicate array values
            tree[node] = combine(tree[node], val);
            return;
        }
        int mid = start + (end - start) / 2;
        if (idx <= mid) update(2 * node, start, mid, idx, val);
        else update(2 * node + 1, mid + 1, end, idx, val);
        tree[node] = combine(tree[2 * node], tree[2 * node + 1]);
    }

    Data query(int node, int start, int end, int l, int r) const {
        if (l > end || r < start || l > r) return {0, 0LL};
        if (l <= start && end <= r) return tree[node];
        int mid = start + (end - start) / 2;
        Data left_ans = query(2 * node, start, mid, l, r);
        Data right_ans = query(2 * node + 1, mid + 1, end, l, r);
        return combine(left_ans, right_ans);
    }
};

// Problem: Count the total number of Longest Increasing (or Non-Decreasing)
//          Subsequences of `a` modulo `MOD`.
// Idea: Coordinate-compress `a` into `[0, U - 1]`. For each `a[i]`, query the
//       best `(len, cnt)` in `[0, comp_idx - 1]` (or `[0, comp_idx]` if
//       non-decreasing), form `{len + 1, (len == 0 ? 1 % MOD : cnt)}`, and
//       merge-update leaf `comp_idx`. Answer is the full-range query count.
// Traps: Returns 0 for empty `a`. Handles negative and large 64-bit `ll` values
//        via coordinate compression.
// Complexity: Time O(N log N), Space O(N).
ll get_lis_count(const vector<ll> &a, bool non_decreasing = false) {
    if (a.empty()) return 0;

    int n = (int)a.size();
    vector<ll> vals = a;
    sort(vals.begin(), vals.end());
    vals.erase(unique(vals.begin(), vals.end()), vals.end());
    int unique_count = (int)vals.size();

    CountSegTreeLIS st(unique_count);

    for (int i = 0; i < n; i++) {
        int comp_idx = (int)(lower_bound(vals.begin(), vals.end(), a[i]) - vals.begin());

        Data best_prev = {0, 0LL};
        int qr = non_decreasing ? comp_idx : (comp_idx - 1);
        if (qr >= 0) {
            best_prev = st.query(1, 0, unique_count - 1, 0, qr);
        }

        Data current_state;
        current_state.len = best_prev.len + 1;
        // Use best_prev.len == 0 (NOT best_prev.cnt == 0, which fails when count % MOD == 0)
        current_state.cnt = (best_prev.len == 0) ? (1LL % MOD) : best_prev.cnt;

        st.update(1, 0, unique_count - 1, comp_idx, current_state);
    }

    Data global_best = st.query(1, 0, unique_count - 1, 0, unique_count - 1);
    return global_best.cnt;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    vector<ll> a = {1, 3, 5, 4, 7};
    cout << get_lis_count(a) << "\n"; // 2 ([1,3,5,7] and [1,3,4,7])

    return 0;
}
