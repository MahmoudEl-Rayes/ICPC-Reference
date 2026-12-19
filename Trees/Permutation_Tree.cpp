// ============================================================================
// Permutation Tree (PQ-Tree for Framed / Contiguous Intervals of a Permutation)
// ============================================================================
// What It Is & When to Use It:
//   - For a 1-based permutation `p[1..n]`, an interval `[l, r]` is "good"
//     (framed / contiguous) iff `max(p[l..r]) - min(p[l..r]) == r - l`.
//   - The Permutation Tree compactly represents ALL good intervals of `p`
//     using at most `2 * n` nodes (`<= 2 * n - 1`).
//   - Built in O(N log N) time and O(N) space (O(N log N) space with binary
//     lifting table `up[2 * N][LG]`).
//   - Reference: CF Gym 101620 Problem I / CF Blog 78898.
//
// Node Types (`ty[u]`):
//   - Leaf (`1 <= u <= n`): represents single element `[i, i]`, `ty[u] = 0`.
//   - Cut Node (`ty[u] == 0`, internal `u > n`): NO proper contiguous sub-block
//     of >= 2 children is a good interval (only the whole node `idx_rng[u]` is).
//   - Join Node (`ty[u] == 1` increasing, `ty[u] == 2` decreasing): EVERY
//     contiguous sub-block of >= 2 children is ALSO a good interval!
//
// Core Arrays & Invariants:
//   - `p[1..n]`: 1-based input permutation of `{1..n}`.
//   - `idx_rng[u] = {L, R}`: index interval (span) in `p` (named `idx_rng`
//     instead of `span` to avoid C++20 `std::span` ambiguity).
//   - `val_rng[u] = {mn, mx}`: value interval in `p`.
//   - `pt[u]`: directed children of `u` in left-to-right `idx_rng` order;
//     `par[u]` = parent (`-1` for root).
//   - Uses monotonic stacks `mx`, `mn` + lazy Range-Add / Range-Min SegTree
//     maintaining `max(p[l..i]) - min(p[l..i]) - (i - l)` (which is `0` iff
//     `[l, i]` is a good interval).
//
// Classic Applications & Recipes:
//   1. Smallest Good Interval Containing `[l, r]` (`min_good_range(l, r)`, O(log N)):
//      - If `l == r`, return `{l, r}`.
//      - Lift `u = l` up via binary lifting `up[u][k]` while
//        `idx_rng[up[u][k]].second < r`, then `u = up[u][0]` (now `u` is LCA(l, r)).
//      - If `ty[u] == 0` (Cut node): answer is `idx_rng[u]`.
//      - If `ty[u] != 0` (Join node): binary search children `pt[u]` for the
//        child containing `l` (`curl + 1`) and the child containing `r`
//        (`curr - 1`); answer is
//        `{idx_rng[pt[u][curl + 1]].first, idx_rng[pt[u][curr - 1]].second}`.
//   2. Count ALL Good Subarrays (`count_good_subarrays()`, O(N)):
//      - Every leaf / cut node contributes `1`; every join node with
//        `k = pt[u].size()` children contributes `1LL * k * (k - 1) / 2`.
//   3. Multi-Testcase Reset:
//      - `build_perm_tree(n)` automatically clears `pt[1..2*n]`, resets
//        `ty[1..2*n]`, `par[1..2*n]`, and rebuilds `seg_build(1, 1, n)`.
//      - Then call `build_lift(root, 0)` if using `min_good_range(l, r)`.
// ============================================================================

const int N = 100005, INF = 1e9 + 7, LG = 19; // UPDATE: max n + 5, LG > __lg(2 * N)

// ============================================================================
// FLATTENED LAZY SEGTREE (1-based [1..n], Range Add + Range Min)
// ============================================================================

int seg_t[4 * N], seg_lz[4 * N];

void seg_push(int u, int b, int e) {
    if (!seg_lz[u]) return;
    seg_t[u] += seg_lz[u];
    if (b != e) {
        seg_lz[u << 1] += seg_lz[u];
        seg_lz[u << 1 | 1] += seg_lz[u];
    }
    seg_lz[u] = 0;
}

void seg_build(int u, int b, int e) {
    seg_t[u] = seg_lz[u] = 0;
    if (b == e) return;
    int mid = (b + e) >> 1;
    seg_build(u << 1, b, mid);
    seg_build(u << 1 | 1, mid + 1, e);
}

void seg_upd(int u, int b, int e, int l, int r, int v) {
    seg_push(u, b, e);
    if (e < l || r < b) return;
    if (l <= b && e <= r) {
        seg_lz[u] += v;
        seg_push(u, b, e);
        return;
    }
    int mid = (b + e) >> 1;
    seg_upd(u << 1, b, mid, l, r, v);
    seg_upd(u << 1 | 1, mid + 1, e, l, r, v);
    seg_t[u] = min(seg_t[u << 1], seg_t[u << 1 | 1]);
}

int seg_qry(int u, int b, int e, int l, int r) {
    seg_push(u, b, e);
    if (e < l || r < b) return INF;
    if (l <= b && e <= r) return seg_t[u];
    int mid = (b + e) >> 1;
    return min(seg_qry(u << 1, b, mid, l, r), seg_qry(u << 1 | 1, mid + 1, e, l, r));
}

// ============================================================================
// PERMUTATION TREE (GLOBALS, BUILD, BINARY LIFTING & QUERIES)
// ============================================================================

int p[N], par[2 * N], ty[2 * N], node_cnt;
pair<int, int> val_rng[2 * N], idx_rng[2 * N];
vector<int> pt[2 * N];
int up[2 * N][LG];

pair<int, int> merge_rng(pair<int, int> a, pair<int, int> b) {
    return {min(a.first, b.first), max(a.second, b.second)};
}

void add_edge(int u, int v) {
    par[v] = u;
    pt[u].push_back(v);
}

bool is_adj(pair<int, int> a, pair<int, int> b) {
    return a.second + 1 == b.first || b.second + 1 == a.first;
}

int rng_len(pair<int, int> a) {
    return a.second - a.first + 1;
}

// Problem: Build the Permutation Tree of 1-based permutation `p[1..n]`.
// Idea: Sweep `i = 1..n` maintaining `max(p[l..i]) - min(p[l..i]) - (i - l)` in
//       the lazy SegTree via monotonic stacks `mx`/`mn`. Merge `cur` with stack
//       top `top` by: (1) appending to matching Join node, (2) creating a new
//       Join node if value-adjacent, or (3) forming a Cut node when SegTree
//       confirms a good interval starts left of `cur`.
// Traps: `p[1..n]` must be a permutation of `1..n`. Automatically resets state
//        for multi-testcase reuse; leaves occupy IDs `1..n`, internal `n+1..id`.
// Complexity: Time O(N log N), Space O(N).
int build_perm_tree(int n) {
    for (int i = 1; i <= 2 * n; ++i) {
        pt[i].clear();
        ty[i] = 0;
        par[i] = -1;
    }
    seg_build(1, 1, n);

    vector<int> mx = {0}, mn = {0}, st;
    int id = n;

    for (int i = 1; i <= n; ++i) {
        while ((int)mx.size() > 1 && p[mx.back()] < p[i]) {
            int r = mx.back();
            mx.pop_back();
            seg_upd(1, 1, n, mx.back() + 1, r, p[i] - p[r]);
        }
        mx.push_back(i);

        while ((int)mn.size() > 1 && p[mn.back()] > p[i]) {
            int r = mn.back();
            mn.pop_back();
            seg_upd(1, 1, n, mn.back() + 1, r, p[r] - p[i]);
        }
        mn.push_back(i);

        if (i > 1) seg_upd(1, 1, n, 1, i - 1, -1);

        int cur = i;
        idx_rng[cur] = {i, i};
        val_rng[cur] = {p[i], p[i]};
        ty[cur] = 0;

        while (!st.empty()) {
            int top = st.back();
            // Case 1: extend existing Join node with matching monotonicity
            if ((ty[top] == 1 && val_rng[top].second + 1 == val_rng[cur].first) ||
                (ty[top] == 2 && val_rng[cur].second + 1 == val_rng[top].first)) {
                add_edge(top, cur);
                idx_rng[top] = merge_rng(idx_rng[top], idx_rng[cur]);
                val_rng[top] = merge_rng(val_rng[top], val_rng[cur]);
                cur = top;
                st.pop_back();
                continue;
            }
            // Case 2: value-adjacent nodes form a new Join node
            if (is_adj(val_rng[top], val_rng[cur])) {
                int u = ++id;
                ty[u] = (val_rng[top].second + 1 == val_rng[cur].first ? 1 : 2);
                add_edge(u, top);
                add_edge(u, cur);
                idx_rng[u] = merge_rng(idx_rng[top], idx_rng[cur]);
                val_rng[u] = merge_rng(val_rng[top], val_rng[cur]);
                cur = u;
                st.pop_back();
                continue;
            }
            // Case 3: check if any good interval [L, i] starts strictly left of cur
            if (seg_qry(1, 1, n, 1, idx_rng[cur].first - 1) > 0) break;
            int u = ++id;
            ty[u] = 0;
            add_edge(u, cur);
            pair<int, int> cur_idx = idx_rng[cur], cur_val = val_rng[cur];
            do {
                int x = st.back();
                st.pop_back();
                add_edge(u, x);
                cur_idx = merge_rng(cur_idx, idx_rng[x]);
                cur_val = merge_rng(cur_val, val_rng[x]);
            } while (rng_len(cur_idx) != rng_len(cur_val));
            reverse(pt[u].begin(), pt[u].end());
            idx_rng[u] = cur_idx;
            val_rng[u] = cur_val;
            cur = u;
        }
        st.push_back(cur);
    }

    node_cnt = id;
    return st.back();
}

// Problem: Precompute binary lifting ancestors `up[u][0..LG-1]` on the tree.
// Idea: Standard DFS from `root` with `p = 0` sentinel (`up[0][k] == 0`).
// Traps: Must be called after `build_perm_tree(n)` before `min_good_range`.
// Complexity: Time O(N log N), Space O(N log N).
void build_lift(int u, int p = 0) {
    up[u][0] = p;
    for (int k = 1; k < LG; ++k) up[u][k] = up[up[u][k - 1]][k - 1];
    for (int v : pt[u]) build_lift(v, u);
}

// Problem: Find the unique shortest good interval `[L, R]` containing `[l, r]`.
// Idea: Lift leaf `l` while `idx_rng[up[u][k]].second < r`, step once to LCA `u`.
//       Cut nodes return `idx_rng[u]`; Join nodes binary search `pt[u]` for the
//       children covering `l` (`curl + 1`) and `r` (`curr - 1`).
// Traps: Assumes `1 <= l <= r <= n` and `build_lift(root, 0)` was called.
// Complexity: Time O(log N), Space O(1).
pair<int, int> min_good_range(int l, int r) {
    if (l == r) return {l, r};
    int u = l;
    for (int k = LG - 1; k >= 0; --k) {
        if (up[u][k] && idx_rng[up[u][k]].second < r) u = up[u][k];
    }
    u = up[u][0];
    if (ty[u] == 0) return idx_rng[u];

    int m = (int)pt[u].size();
    int lo = 0, hi = m - 1, curl = -1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        if (idx_rng[pt[u][mid]].second < l) curl = mid, lo = mid + 1;
        else hi = mid - 1;
    }
    lo = 0, hi = m - 1;
    int curr = m;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        if (idx_rng[pt[u][mid]].first > r) curr = mid, hi = mid - 1;
        else lo = mid + 1;
    }
    return {idx_rng[pt[u][curl + 1]].first, idx_rng[pt[u][curr - 1]].second};
}

// Problem: Count ALL good subarrays `[l, r]` of `p[1..n]`.
// Idea: Each leaf and Cut node accounts for 1 good interval (`idx_rng[u]`); each
//       Join node with `k` children accounts for all `k * (k - 1) / 2`
//       contiguous blocks of >= 2 children.
// Traps: Answer can reach `n * (n + 1) / 2` (~5e9 for n = 1e5); use `long long`.
// Complexity: Time O(N), Space O(1).
long long count_good_subarrays() {
    long long ans = 0;
    for (int u = 1; u <= node_cnt; ++u) {
        if (ty[u]) {
            int k = (int)pt[u].size();
            ans += 1LL * k * (k - 1) / 2;
        } else {
            ans += 1;
        }
    }
    return ans;
}
