// ============================================================================
// Mo's Algorithm on Trees (Euler Tour Flattening - Offline Path Queries)
// ============================================================================
// When to use:
//   - Offline path queries on a static tree (e.g., number of distinct values
//     on the simple path between `u` and `v`) where state cannot be merged by
//     HLD / SegTree in O(log N) per node.
//   - For offline SUBTREE queries (no LCA needed), use `Mos_On_Trees_Subtrees.cpp`.
//
// Query Mapping Rules (swap so `st[u] <= st[v]` first):
//   - Case 1 (`LCA(u, v) == u`, includes `u == v` and ancestor-descendant):
//       * Range: `[st[u], st[v]]`, `qry.lca = -1` (do NOT toggle LCA).
//   - Case 2 (`LCA(u, v) != u`, separate branches):
//       * Range: `[en[u], st[v]]`, `qry.lca = lca`.
//       * MUST manually `toggle(lca)` ON before reading the answer and
//         `toggle(lca)` OFF immediately after so Mo's pointers stay valid.
//
// Complexities (N = vertices, Q = queries):
//   - LCA Build + Euler Tour: O(N log N)
//   - Mo's Processing:        O(N sqrt(Q) + Q log Q)
//   - Cleanup:                O(N) per test case via pointer unwind
//   - Space:                  O(N log N + MAXV)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. `ft` MUST have size `2 * N` (`N << 1`).
//   - Values `a[1..n]` must lie in `[0, MAXV - 1]` (coordinate compress first
//     if node values can be negative or > 10^6).
//   - Toggle logic: `vis[node] ^= 1`. Because each off-path subtree node
//     appears twice in the Euler range, it is added then removed (net 0).
//   - Multi-testcases: NEVER `memset(freq, ...)` per test case (O(T * MAXV) TLE).
//     Unwinding `while (l <= r) toggle(ft[l++]);` resets `vis`, `freq`, and
//     `current_ans` in O(N).
//   - Safe for `n == 0`, `n == 1`, `q == 0`, `n >= N`, `u == v`, and invalid
//     endpoints.
// ============================================================================

// ============================================================================
// 1. LCA Engine (Required for path routing)
// ============================================================================
// Problem: Answer O(log N) Lowest Common Ancestor and K-th ancestor queries
//          on a 1-based rooted tree.
// Idea: Precompute `up[node][lg]` = 2^lg-th ancestor with dynamic
//       `LOG = (n > 0 ? __lg(n) + 2 : 1)` and root self-loop `up[1][*] = 1`.
// Traps: Safe for `n == 0` and `n == 1`; returns -1 on invalid nodes or k < 0.
// Complexity: Build O(N log N), Query O(log N), Space O(N log N).
struct LCA {
    int n, LOG;
    vector<int> depth;
    vector<vector<int>> up;

    LCA(int n, const vector<vector<int>> &adj)
        : n(n), LOG(n > 0 ? __lg(n) + 2 : 1), depth(n + 1, 0) {
        up.assign(n + 1, vector<int>(LOG, 0));
        DFS(1, 1, adj);
    }

    void DFS(int node, int par, const vector<vector<int>> &adj) {
        up[node][0] = par;
        for (int lg = 1; lg < LOG; ++lg) {
            up[node][lg] = up[up[node][lg - 1]][lg - 1];
        }
        for (int ch : adj[node]) {
            if (ch != par) {
                depth[ch] = depth[node] + 1;
                DFS(ch, node, adj);
            }
        }
    }

    int kth_anc(int node, int k) const {
        if (k < 0 || depth[node] < k) return -1;
        for (int lg = 0; lg < LOG; ++lg) {
            if ((k >> lg) & 1) node = up[node][lg];
        }
        return node;
    }

    int get_lca(int u, int v) const {
        if (depth[v] < depth[u]) swap(u, v);
        v = kth_anc(v, depth[v] - depth[u]);
        if (u == v) return u;
        for (int lg = LOG - 1; lg >= 0; --lg) {
            if (up[u][lg] != up[v][lg]) {
                u = up[u][lg];
                v = up[v][lg];
            }
        }
        return up[u][0];
    }
};

// ============================================================================
// 2. Mo's Structs & Globals
// ============================================================================
const int N = 100005;     // UPDATE: max number of vertices + 5
const int MAXV = 1000005; // UPDATE: max node value + 5 (or N after coordinate compression)
int SQ = 320;             // Set dynamically to (int)sqrt(2 * n) + 1

// Problem: Represent an offline tree path query mapped onto the 2N Euler tour
//          array and order queries to minimize Mo's pointer movement.
// Idea: Sort by block `l / SQ` with alternating `r` direction (snake / parity
//       order) to cut right-pointer movement roughly in half.
// Traps: `SQ` must be >= 1 before sorting; set `lca = -1` for Case 1 queries.
// Complexity: Comparator O(1), Sorting O(Q log Q).
struct Query {
    int l, r, lca, idx;

    // Standard Block Sorting (Hilbert order can also be used here for strict TL)
    bool operator<(const Query &b) const {
        if (l / SQ != b.l / SQ) return l / SQ < b.l / SQ;
        return (l / SQ & 1) ? r < b.r : r > b.r;
    }
};

int st[N], en[N], ft[N << 1];
int a[N], vis[N], freq[MAXV];
int timer = 0, current_ans = 0;

// Problem: Flatten a 1-based tree into `ft[1..2n]` recording entry `st[u]` and
//          exit `en[u]` timestamps for Mo's path query mapping.
// Idea: Append `node` to `ft` both upon entering and upon leaving its DFS frame.
// Traps: Reset `timer = 0` before calling.
// Complexity: Time O(N), Space O(N) call stack.
void dfs_euler(int node, int par, const vector<vector<int>> &adj) {
    st[node] = ++timer;
    ft[timer] = node;

    for (int ch : adj[node]) {
        if (ch != par) dfs_euler(ch, node, adj);
    }

    en[node] = ++timer;
    ft[timer] = node;
}

// Problem: Flip membership of `node` in the active path set and update the
//          distinct-value count `current_ans` in O(1).
// Idea: XOR `vis[node]`. Transition 0 -> 1 adds `a[node]` to `freq[]`;
//       transition 1 -> 0 removes `a[node]` from `freq[]`.
// Traps: Ensure `a[node]` lies in `[0, MAXV - 1]`.
// Complexity: Time O(1), Space O(1).
void toggle(int node) {
    int val = a[node];

    vis[node] ^= 1; // Toggle state
    if (vis[node]) {
        // Adding a node
        if (freq[val] == 0) current_ans++;
        freq[val]++;
    } else {
        // Removing a node
        freq[val]--;
        if (freq[val] == 0) current_ans--;
    }
}

// Problem: Answer Q offline distinct-values-on-path queries on a 1-based tree.
// Idea: Build LCA + 2N Euler tour, map each `(u, v)` to Case 1 `[st[u], st[v]]`
//       or Case 2 `[en[u], st[v]] + lca`, sweep Mo's pointers (expanding before
//       shrinking), toggle LCA temporarily for Case 2, and unwind `[l, r]` at
//       the end for O(N) multi-testcase cleanup.
// Traps: Ensure values in `vals[1..n]` are in `[0, MAXV - 1]` (coordinate
//        compress otherwise).
// Complexity: Time O(N log N + N sqrt(Q) + Q log Q), Space O(N log N + MAXV).
vector<int> mos_on_trees(int n, const vector<vector<int>> &adj,
                         const vector<int> &vals,
                         const vector<pair<int, int>> &qs) {
    int q = (int)qs.size();
    SQ = max(1, (int)sqrt(2 * n) + 1);
    timer = 0;
    current_ans = 0;
    for (int i = 1; i <= n; ++i) a[i] = vals[i];

    // 1. Build LCA and Euler Tour
    LCA lca_engine(n, adj);
    dfs_euler(1, 0, adj);

    // 2. Map Queries
    vector<Query> queries;
    queries.reserve(q);
    for (int i = 0; i < q; ++i) {
        int u = qs[i].first, v = qs[i].second;

        if (st[u] > st[v]) swap(u, v); // Rule: u must be discovered before v

        int lca = lca_engine.get_lca(u, v);
        Query qry;
        qry.idx = i;

        if (lca == u) {
            qry.l = st[u];
            qry.r = st[v];
            qry.lca = -1; // Flag to NOT manually process LCA
        } else {
            qry.l = en[u];
            qry.r = st[v];
            qry.lca = lca; // Must be processed manually
        }
        queries.push_back(qry);
    }

    sort(queries.begin(), queries.end());

    // 3. Process Queries (always expand BEFORE shrinking)
    vector<int> answers(q, 0);
    int l = 1, r = 0;

    for (const auto &qry : queries) {
        while (l > qry.l) toggle(ft[--l]);
        while (r < qry.r) toggle(ft[++r]);
        while (l < qry.l) toggle(ft[l++]);
        while (r > qry.r) toggle(ft[r--]);

        // Manually toggle LCA if it's Case 2
        if (qry.lca != -1) toggle(qry.lca);

        // Record answer
        answers[qry.idx] = current_ans;

        // Revert the manual LCA toggle so it doesn't corrupt the pointers
        if (qry.lca != -1) toggle(qry.lca);
    }

    // 4. O(N) Cleanup for multi-testcases (resets vis[], freq[], current_ans to 0)
    while (l <= r) toggle(ft[l++]);
    return answers;
}

int main() {
    // Tree: 1-2, 1-3, 2-4, 2-5, 3-6
    // Values: a[1]=10, a[2]=20, a[3]=10, a[4]=30, a[5]=20, a[6]=40
    int n = 6;
    vector<int> vals = {0, 10, 20, 10, 30, 20, 40};
    vector<vector<int>> adj(n + 1);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}, {3, 6}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    // Queries cover: Case 1 (u == v), Case 1 (ancestor), Case 2 (cross-branch)
    vector<pair<int, int>> qs = {{4, 4}, {1, 4}, {4, 5}, {4, 6}};
    vector<int> ans = mos_on_trees(n, adj, vals, qs);

    // Expected: (4,4)->1, (1,4)->3, (4,5)->2, (4,6)->4
    for (int i = 0; i < (int)ans.size(); ++i) {
        cout << "Distinct on path (" << qs[i].first << ", " << qs[i].second
             << "): " << ans[i] << "\n";
    }
    return 0;
}
