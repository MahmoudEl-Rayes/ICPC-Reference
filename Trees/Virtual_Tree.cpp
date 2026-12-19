// ============================================================================
// Virtual Tree (Auxiliary Tree) - Compressed Tree DP on K Special Nodes
// ============================================================================
// When to use:
//   - Answer Q queries each giving K_i "special" nodes when `sum(K_i) <= N`
//     (e.g., <= 2e5), running O(K_i) tree DP on only the special nodes plus
//     their pairwise LCAs (at most 2*K_i - 1 vertices total).
//   - Supports BOTH unweighted trees (virtual edge weight = `depth[v] - depth[u]`)
//     and weighted trees (precompute `real_dist[u]` from root once, then
//     virtual edge weight = `real_dist[v] - real_dist[u]`).
//
// Complexities (N = tree vertices, K = query nodes):
//   - Precomputation (constructor): O(N log N)
//   - `build(nodes)`:               O(K log K)
//   - `reset(nodes)`:               O(K)
//   - Space:                        O(N log N)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. `vt_adj` is DIRECTED parent -> child (no `par`
//     needed in Virtual Tree DFS).
//   - STEINER LCA NODES: `build(nodes)` appends extra LCA nodes to `nodes`!
//     ALWAYS check `vt.spec[u]` inside your DP (`1` = original special query
//     node, `0` = Steiner LCA node added purely to connect the tree).
//   - O(K) CLEANUP ONLY: NEVER use `memset` or `for (int i = 1; i <= n; i++)`
//     to clear DP arrays or `spec[]` per query (causes TLE). Loop ONLY over the
//     modified `nodes` vector and call `vt.reset(nodes)` after each query.
//   - Safe for `n == 0`, `n == 1`, empty `nodes`, duplicate query nodes, and
//     line/star trees.
// ============================================================================

#define all(v) v.begin(), v.end()

// Problem: Compress an N-node tree onto K query nodes and their LCAs in
//          O(K log K) time while tracking which nodes are original special
//          nodes (`spec[u] == 1`) vs added Steiner LCA nodes (`spec[u] == 0`).
// Idea: Precompute DFS entry/exit times `in`/`out`, `depth`, and binary-lifting
//       `up` with dynamic `LG = (n > 0 ? __lg(n) + 2 : 1)`. To build a virtual
//       tree: sort query nodes by `in[u]`, append adjacent LCAs, re-sort &
//       unique, then wire parent -> child edges in one monotone stack pass.
// Traps: `build(nodes)` mutates `nodes` to contain all <= 2K - 1 virtual tree
//        vertices (and returns -1 if `nodes` is empty / invalid). Call
//        `reset(nodes)` after each query for O(K) cleanup of `spec` and `vt_adj`.
// Complexity: Precompute O(N log N), Build O(K log K), Reset O(K), Space O(N log N).
struct VirtualTree {
    int n, LG, timer;
    vector<int> in, out, depth, spec, last_nodes;
    vector<vector<int>> up;
    vector<vector<int>> vt_adj; // Directed parent -> child adjacency list

    VirtualTree(int n, const vector<vector<int>> &adj, int root = 1)
        : n(n), timer(0), in(n + 1, 0), out(n + 1, 0),
          depth(n + 1, 0), spec(n + 1, 0), vt_adj(n + 1) {
        LG = (n > 0 ? __lg(n) + 2 : 1);
        up.assign(n + 1, vector<int>(LG, root));
        dfs_lca(root, root, 0, adj);
    }

    void dfs_lca(int u, int p, int d, const vector<vector<int>> &adj) {
        in[u] = ++timer;
        depth[u] = d;
        up[u][0] = p;

        for (int i = 1; i < LG; i++) {
            up[u][i] = up[up[u][i - 1]][i - 1];
        }

        for (int v : adj[u]) {
            if (v != p) dfs_lca(v, u, d + 1, adj);
        }
        out[u] = timer;
    }

    bool upper(int u, int v) const {
        return in[u] <= in[v] && out[v] <= out[u];
    }

    int lca(int u, int v) const {
        if (upper(u, v)) return u;
        if (upper(v, u)) return v;
        for (int i = LG - 1; i >= 0; i--) {
            if (!upper(up[u][i], v)) u = up[u][i];
        }
        return up[u][0];
    }

    // Sort nodes by DFS entry time `in[u]` in O(K log K) without lambdas
    void sort_by_tin(vector<int> &nodes) const {
        vector<pair<int, int>> ord;
        ord.reserve(nodes.size());
        for (int u : nodes) ord.push_back({in[u], u});
        sort(all(ord));
        for (int i = 0; i < (int)ord.size(); i++) nodes[i] = ord[i].second;
    }

    // O(K) per-query cleanup of spec[] and vt_adj[]
    void reset(const vector<int> &nodes) {
        for (int u : nodes) {
            spec[u] = 0;
            vt_adj[u].clear();
        }
        last_nodes.clear();
    }

    int build(vector<int> &nodes) {
        // Safety O(K_prev) cleanup if caller skipped reset() on the previous query
        if (!last_nodes.empty()) reset(last_nodes);
        if (nodes.empty()) return -1;

        for (int u : nodes) spec[u] = 1;

        sort_by_tin(nodes);
        nodes.erase(unique(all(nodes)), nodes.end());

        // Append pairwise LCAs (Steiner nodes keep spec[lca] == 0 unless already marked)
        int k = (int)nodes.size();
        for (int i = 1; i < k; i++) {
            nodes.push_back(lca(nodes[i - 1], nodes[i]));
        }

        sort_by_tin(nodes);
        nodes.erase(unique(all(nodes)), nodes.end());

        // Clear ONLY adjacency lists of nodes involved in this query: O(K)
        for (int u : nodes) {
            vt_adj[u].clear();
        }

        stack<int> stk;
        for (int u : nodes) {
            while (stk.size() >= 2 && !upper(stk.top(), u)) {
                int v = stk.top();
                stk.pop();
                vt_adj[stk.top()].push_back(v);
            }
            stk.push(u);
        }

        while (stk.size() >= 2) {
            int v = stk.top();
            stk.pop();
            vt_adj[stk.top()].push_back(v);
        }

        last_nodes = nodes;
        return stk.top();
    }
};

// Example Virtual Tree DP: sum of pairwise distances among K special nodes
// AND total Steiner subtree weight (demonstrates spec[u] vs Steiner LCA nodes)
vector<int> sub_spec;
ll pair_dist_sum = 0, steiner_weight = 0;

void dfs_vt_example(int u, int total_spec, const VirtualTree &vt) {
    sub_spec[u] = vt.spec[u]; // 1 if original special node, 0 if Steiner LCA node
    for (int v : vt.vt_adj[u]) {
        // Unweighted virtual edge weight; for weighted trees use real_dist[v] - real_dist[u]
        ll w = vt.depth[v] - vt.depth[u];
        dfs_vt_example(v, total_spec, vt);
        sub_spec[u] += sub_spec[v];
        steiner_weight += w;
        pair_dist_sum += w * sub_spec[v] * (total_spec - sub_spec[v]);
    }
}

int main() {
    // Tree: 1-2, 1-3, 2-4, 2-5, 3-6, 6-7
    int n = 7;
    vector<vector<int>> adj(n + 1);
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}, {2, 5}, {3, 6}, {6, 7}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    VirtualTree vt(n, adj, 1);
    sub_spec.assign(n + 1, 0);

    // Query special nodes {4, 5, 7} -> Steiner LCAs {2, 1} are added with spec == 0
    vector<int> nodes = {4, 5, 7};
    int k_unique = (int)nodes.size();
    int root = vt.build(nodes);

    pair_dist_sum = 0;
    steiner_weight = 0;
    dfs_vt_example(root, k_unique, vt);

    // Distances: d(4,5)=2, d(4,7)=5, d(5,7)=5 => sum = 12; Steiner edges = 6
    cout << "VT root: " << root << ", VT node count: " << nodes.size() << "\n";
    cout << "Pairwise dist sum: " << pair_dist_sum << ", Steiner edges: " << steiner_weight << "\n";

    // Critical O(K) cleanup: loop ONLY over modified `nodes`
    for (int u : nodes) sub_spec[u] = 0;
    vt.reset(nodes);
    return 0;
}
