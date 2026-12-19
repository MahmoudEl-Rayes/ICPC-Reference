// ============================================================================
// Centroid Decomposition + Centroid Tree LCA & O(1) Static Path Helpers
// ============================================================================
// Contents:
//   - Part 1: Minimal core Centroid Decomposition
//       (`get_sz`, `get_centroid`, `calc_dist`, `decompose`).
//   - Part 2: Centroid Tree LCA & O(1) static path helpers
//       (`lca_cent_climb`, `build_cent_lca`, `lca_cent`, `in_component`,
//        `dist_o1`, `calc_dp`, `build_dp`, `query_path_o1`).
//
// Complexities (N = vertices, centroid tree height <= floor(log2(N))):
//   - Build (`decompose`, `build_cent_lca`, `build_dp`): O(N log N) time & space
//   - `lca_cent`, `dist_o1`, `in_component`, `query_path_o1`: O(1) time
//   - `lca_cent_climb`: O(log N) time (uses only `par[]` and `level[]`, no RMQ)
//
// Multi-Testcase Reset & Indexing:
//   - Reset between test cases:
//       fill(del, del + n + 1, false);
//       for (int i = 1; i <= n; i++) adj[i].clear();
//   - Uses `-1` as parent sentinel (`p = -1`) so it works for both 0-based
//     `[0..n-1]` and 1-based `[1..n]` graphs (for 0-based: call `decompose(0)`,
//     reset `del[0..n-1]` / `adj[0..n-1]`, and loop `0..n-1` in Part 2).
// ============================================================================

// ============================================================================
// PART 1: CORE CENTROID DECOMPOSITION
// ============================================================================

const int N = 200005, LOG = 20; // UPDATE: max vertices, LOG > __lg(2 * N)

vector<int> adj[N]; // UPDATE: vector<pair<int, int>> for weighted trees
int sz[N], par[N], level[N];
long long dist[LOG][N];
bool del[N];

// Problem: Compute subtree sizes `sz[]` in the current undeleted component.
// Idea: Standard DFS ignoring parent `p` and already-deleted centroids `del[]`.
// Traps: Always pass `p = -1` at the start so 0-based vertex 0 is valid.
// Complexity: Time O(component size), Space O(component height) stack.
int get_sz(int u, int p) {
    sz[u] = 1;
    for (int v : adj[u]) {
        if (v != p && !del[v]) sz[u] += get_sz(v, u);
    }
    return sz[u];
}

// Problem: Find a centroid of the current component of size `tot`.
// Idea: Walk down any undeleted child with `sz[v] * 2 > tot`; when none
//       exists, every resulting sub-component has size <= tot / 2.
// Traps: Call `get_sz(u, -1)` immediately before so `sz[]` is fresh.
// Complexity: Time O(component size), Space O(component height) stack.
int get_centroid(int u, int p, int tot) {
    for (int v : adj[u]) {
        if (v != p && !del[v] && sz[v] * 2 > tot)
            return get_centroid(v, u, tot);
    }
    return u;
}

// Problem: Record distances from centroid at depth `lvl` to all component nodes.
// Idea: DFS from centroid storing `dist[lvl][u] = dep` across undeleted nodes.
// Traps: For weighted trees, pass `dep + w` instead of `dep + 1`.
// Complexity: Time O(component size), Space O(N log N) total table.
void calc_dist(int u, int p, int lvl, long long dep = 0) {
    dist[lvl][u] = dep;
    for (int v : adj[u]) {
        if (v != p && !del[v]) calc_dist(v, u, lvl, dep + 1);
    }
}

// Problem: Build the Centroid Tree (`par[]`, `level[]`, `dist[][]`).
// Idea: Find component centroid `cent`, record its centroid parent/level and
//       distances, mark `del[cent] = true`, and recurse on remaining components.
// Traps: Reset `del[]` and `adj[]` between test cases. `par[cent_root] = -1`.
// Complexity: Time O(N log N), Space O(N log N).
void decompose(int u = 1, int p = -1, int lvl = 0) {
    int tot = get_sz(u, -1);
    int cent = get_centroid(u, -1, tot);
    par[cent] = p;
    level[cent] = lvl;
    calc_dist(cent, -1, lvl);
    // Offline D&C hook: process all paths passing through `cent` here.
    del[cent] = true;
    for (int v : adj[cent]) {
        if (!del[v]) decompose(v, cent, lvl + 1);
    }
}

// ============================================================================
// PART 2: CENTROID TREE LCA & O(1) STATIC PATH HELPERS
// ============================================================================

// Problem: Find LCA of `u` and `v` in the Centroid Tree without RMQ arrays.
// Idea: Lift the deeper node via `par[]` until `level[u] == level[v]`, then
//       lift both together until they meet.
// Traps: Requires `decompose()` first.
// Complexity: Time O(log N), Space O(1).
int lca_cent_climb(int u, int v) {
    if (level[u] < level[v]) swap(u, v);
    while (level[u] > level[v]) u = par[u];
    while (u != v) u = par[u], v = par[v];
    return u;
}

vector<int> cent_adj[N];
int cent_root, euler[2 * N], tin[N], tout[N], timer, st[LOG][2 * N];

int better(int a, int b) {
    return level[a] < level[b] ? a : b;
}

void dfs_cent(int u) {
    tin[u] = timer;
    euler[timer++] = u;
    for (int v : cent_adj[u]) {
        dfs_cent(v);
        euler[timer++] = u;
    }
    tout[u] = timer - 1;
}

// Problem: Precompute Euler Tour + Sparse Table RMQ on the Centroid Tree for
//          O(1) `lca_cent`, `in_component`, `dist_o1`, and `query_path_o1`.
// Idea: Reconstruct centroid children `cent_adj` from `par[]`, run Euler tour
//       recording `[tin[u], tout[u]]`, and build Sparse Table ordered by `level[]`.
// Traps: Call after `decompose()`. Euler length is `2N - 1`, so `LOG > __lg(2N)`.
// Complexity: Time O(N log N), Space O(N log N).
void build_cent_lca(int n) {
    for (int i = 1; i <= n; i++) cent_adj[i].clear(); // 0-based: i = 0; i < n
    cent_root = -1;
    for (int i = 1; i <= n; i++) { // 0-based: i = 0; i < n
        if (par[i] == -1) cent_root = i;
        else cent_adj[par[i]].push_back(i);
    }
    timer = 0;
    dfs_cent(cent_root);
    for (int i = 0; i < timer; i++) st[0][i] = euler[i];
    for (int k = 1; (1 << k) <= timer; k++) {
        for (int i = 0; i + (1 << k) <= timer; i++)
            st[k][i] = better(st[k - 1][i], st[k - 1][i + (1 << (k - 1))]);
    }
}

// Problem: Return LCA of `u` and `v` in the Centroid Tree in O(1).
// Idea: RMQ over `euler[tin[u]..tin[v]]` minimizing `level[]`. Note: `c = lca_cent(u, v)`
//       ALWAYS lies on the unique simple path `u <-> v` in the original tree.
// Traps: Requires `build_cent_lca(n)` first.
// Complexity: Time O(1), Space O(1).
int lca_cent(int u, int v) {
    int l = tin[u], r = tin[v];
    if (l > r) swap(l, r);
    int k = __lg(r - l + 1);
    return better(st[k][l], st[k][r - (1 << k) + 1]);
}

// Problem: Test whether vertex `u` lies in centroid `c`'s component in O(1).
// Idea: `u` is in `c`'s component iff `u` is in `c`'s subtree in the Centroid Tree.
// Traps: Requires `build_cent_lca(n)` first.
// Complexity: Time O(1), Space O(1).
bool in_component(int c, int u) {
    return tin[c] <= tin[u] && tin[u] <= tout[c];
}

// Problem: Compute original-tree distance `dist(u, v)` in O(1).
// Idea: `c = lca_cent(u, v)` lies on the simple path `u <-> v`, so
//       `dist(u, v) = dist(c, u) + dist(c, v) = dist[level[c]][u] + dist[level[c]][v]`.
// Traps: Works for unweighted and weighted trees (including negative weights).
// Complexity: Time O(1), Space O(1).
long long dist_o1(int u, int v) {
    int c = lca_cent(u, v);
    return dist[level[c]][u] + dist[level[c]][v];
}

// Problem: Answer O(1) static path aggregate queries on vertex values `val[]`
//          for any associative commutative op (including non-idempotent ops
//          like sum, XOR, or mod product, with zero inverse required).
// Idea: For each centroid `c` at `lvl = level[c]`, nodes in `c`'s component are
//       exactly the connected component of `c` in `adj[]` with `level[v] > lvl`.
//       Set `dp[lvl][c] = ID` and DFS children from `ID` (excluding `val[c]`),
//       so `query_path_o1(u, v) = merge_op(dp[l][u], val[c], dp[l][v])` counts
//       every vertex on `u <-> v` exactly once (including `u == v` and `u == c`).
//       Idempotent ops (min/max/gcd): set `dp[lvl][c] = val[c]`, DFS children
//       from `val[c]`, and query `merge_op(dp[l][u], dp[l][v])` directly.
// Traps: For edge weights, pass `merge_op(cur, w)` and query `merge_op(dp[l][u], dp[l][v])`.
//        For non-commutative ops (e.g., matrices), keep `dp_up` (`u->c`) and `dp_dn` (`c->v`).
// Complexity: Build O(N log N), Query O(1), Space O(N log N).
long long val[N], dp[LOG][N];
const long long ID = 0; // UPDATE: 0 for sum/XOR, 1 for prod, LLONG_MAX for min

long long merge_op(long long a, long long b) {
    return a + b; // UPDATE: swap for a ^ b, min(a, b), gcd(a, b), etc.
}

void calc_dp(int u, int p, int lvl, long long cur) {
    dp[lvl][u] = cur;
    for (int v : adj[u]) {
        if (v != p && level[v] > lvl)
            calc_dp(v, u, lvl, merge_op(cur, val[v]));
    }
}

void build_dp(int n) {
    for (int c = 1; c <= n; c++) { // 0-based: c = 0; c < n
        int lvl = level[c];
        dp[lvl][c] = ID;
        for (int v : adj[c]) {
            if (level[v] > lvl) calc_dp(v, c, lvl, merge_op(ID, val[v]));
        }
    }
}

long long query_path_o1(int u, int v) {
    int c = lca_cent(u, v);
    int l = level[c];
    return merge_op(merge_op(dp[l][u], val[c]), dp[l][v]);
}
