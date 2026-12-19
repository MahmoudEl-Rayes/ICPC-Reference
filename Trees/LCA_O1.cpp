// ============================================================================
// O(1) Query LCA (Euler Tour + RMQ Sparse Table)
// ============================================================================
// When to use:
//   - Heavy LCA / distance query workloads (> 10^6 queries, e.g., inside
//     Centroid Decomposition, Mo's on Trees, or Virtual Tree).
//   - If you also need K-th ancestor or static path aggregates, use `LCA.cpp`.
//
// Complexities (N = vertices, Euler tour length = 2N - 1):
//   - Build (`init_lca`): O(N log N)
//   - `lca(u, v)`:        O(1)
//   - `dist(u, v)`:       O(1)
//   - Space:              O(N log N) (~32 MB for N = 2e5)
//
// Indexing & Traps:
//   - Works with BOTH 0-based `[0..n-1]` and 1-based `[1..n]` node IDs; pass
//     the matching `root` to `init_lca(root)` (default is `1`).
//   - Maximum node ID must be strictly `< MAXN`.
//   - Euler tour size is `2N - 1`, NOT `N`; `SparseTable` computes `LOG`
//     dynamically from `v.size()` so there is no hardcoded `LOG` overflow.
//   - Call `clear_lca(n)` between test cases; `lca()` / `dist()` return -1 on
//     invalid or unvisited nodes.
// ============================================================================

const int MAXN = 200005; // UPDATE: Max vertices (must be strictly > max node ID)

// Problem: Answer O(1) Range Minimum Index Queries on a static array `v`
//          (specifically the Euler-tour depth array `lvl`).
// Idea: Precompute `g[k][i]` = index of the minimum value in `[i, i + 2^k - 1]`
//       using dynamic `LOG = (n > 0 ? __lg(n) + 2 : 1)` and precomputed `pre[]`
//       floor-logs so `[l, r]` is covered by two overlapping blocks of size `2^k`.
// Traps: `query(l, r)` requires `0 <= l <= r < n`. Safe when `v` is empty.
// Complexity: Build O(M log M), Query O(1), Space O(M log M) where M = |v|.
struct SparseTable {
    vector<int> p;
    vector<int> pre;
    vector<vector<int>> g;

    void build(const vector<int> &v) {
        int n = (int)v.size();
        p = v;
        if (n == 0) {
            g.clear();
            pre.clear();
            return;
        }
        int LOG = (n > 0 ? __lg(n) + 2 : 1);
        g.assign(LOG, vector<int>(n));
        pre.assign(n + 1, 0);

        // Precompute floor(log2(len)) for O(1) range queries
        pre[1] = 0;
        for (int i = 2; i <= n; i++)
            pre[i] = pre[i >> 1] + 1;

        // Base case: intervals of length 2^0 = 1
        for (int i = 0; i < n; i++)
            g[0][i] = i;

        // Build Sparse Table for intervals of length 2^k
        for (int k = 1; k < LOG; k++) {
            for (int i = 0; i + (1 << k) <= n; i++) {
                int a = g[k - 1][i];
                int b = g[k - 1][i + (1 << (k - 1))];
                g[k][i] = (v[a] <= v[b] ? a : b);
            }
        }
    }

    int query(int l, int r) const {
        int d = r - l + 1;
        int k = pre[d];
        int a = g[k][l];
        int b = g[k][r - (1 << k) + 1];
        return (p[a] <= p[b] ? a : b);
    }
} st;

vector<int> adj[MAXN];
vector<int> d(MAXN, 0), in(MAXN, -1), lvl, tree;

// Problem: Reset adjacency lists and Euler tour state for nodes `[0..n]`
//          between test cases.
// Idea: Clear only `[0..n]` in O(N) instead of clearing all `MAXN` entries.
// Traps: Silently returns if `n < 0 || n >= MAXN`.
// Complexity: Time O(N), Space O(1).
void clear_lca(int n) {
    tree.clear();
    lvl.clear();
    for (int i = 0; i <= n; i++) {
        adj[i].clear();
        in[i] = -1;
        d[i] = 0;
    }
}

// Problem: Generate the 2N - 1 Euler tour (`tree` and depth array `lvl`) and
//          record each node's first arrival position `in[u]`.
// Idea: Append `u` when entering `u` and again after returning from each child;
//       the LCA of `u` and `v` is the shallowest node between `in[u]` and `in[v]`.
// Traps: Ensure `n < MAXN`.
// Complexity: Time O(N), Space O(N).
void dfs(int u, int p) {
    in[u] = (int)tree.size();
    tree.push_back(u);
    lvl.push_back(d[u]);

    for (int v : adj[u]) {
        if (v != p) {
            d[v] = d[u] + 1;
            dfs(v, u);

            // Return to parent after visiting the subtree of child `v`
            tree.push_back(u);
            lvl.push_back(d[u]);
        }
    }
}

// Problem: Build the Euler Tour + Sparse Table for O(1) LCA and distance queries.
// Idea: Run `dfs(root, -1)` to build `tree` and `lvl`, then `st.build(lvl)`.
// Traps: Call ONCE after adding all edges. Pass `root = 0` for 0-based trees,
//        `root = 1` for 1-based trees.
// Complexity: Time O(N log N), Space O(N log N).
void init_lca(int root = 1) {
    tree.clear();
    lvl.clear();
    d[root] = 0;
    dfs(root, -1);
    st.build(lvl);
}

// Problem: Return the Lowest Common Ancestor of `u` and `v` in O(1) time.
// Idea: Query RMQ on `[min(in[u], in[v]), max(in[u], in[v])]` in `lvl`.
// Traps: Call `init_lca(root)` before querying.
// Complexity: Time O(1), Space O(1).
int lca(int u, int v) {
    int l = in[u], r = in[v];
    if (l > r) swap(l, r);
    int idx = st.query(l, r);
    return tree[idx];
}

// Problem: Return the unweighted shortest-path edge count between `u` and `v`.
// Idea: `d[u] + d[v] - 2 * d[lca(u, v)]`.
// Traps: Call `init_lca(root)` before querying.
// Complexity: Time O(1), Space O(1).
int dist(int u, int v) {
    return d[u] + d[v] - 2 * d[lca(u, v)];
}

int main() {
    // 1-based tree: 1-2, 1-3, 2-4, 2-5, 3-6
    int n = 6;
    clear_lca(n);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}, {3, 6}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }
    init_lca(1);

    cout << "LCA(4, 5): " << lca(4, 5) << "\n";
    cout << "LCA(4, 6): " << lca(4, 6) << "\n";
    cout << "Dist(4, 6): " << dist(4, 6) << "\n";
    return 0;
}
