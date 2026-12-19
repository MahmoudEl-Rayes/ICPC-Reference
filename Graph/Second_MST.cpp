// ============================================================================
// Second Best Minimum Spanning Tree (Fast LCA + Binary Lifting) & Minimax Path
// ============================================================================
// When to use:
//   - Strictly greater Second Best MST (`cost > mst_cost`) OR Non-Strict
//     Second Best MST (`cost >= mst_cost`, distinct edge set) for large graphs
//     (V, E <= 2e5).
//   - Minimax path queries `get_path_max(u, v).first`: minimum possible max
//     edge weight over all paths between `u` and `v` in O(log V) per query.
//   - For tiny graphs (V <= 1000, E <= 3000) needing only non-strict 2nd MST,
//     `Second_MST_Naive.cpp` is shorter to type.
//
// Complexities (V = vertices, E = edges):
//   - build_mst:      O(E log E)
//   - init_lca:       O(V log V)
//   - get_path_max:   O(log V)
//   - get_second_mst: O(E log V)
//   - Space:          O(V log V + E)
//
// Indexing & Traps:
//   - 1-BASED indexing `[1..n]` (LCA roots the MST at vertex 1).
//   - Uses `-INF` (NOT `-1`) as the empty-edge sentinel so negative and zero
//     edge weights work identically to positive weights.
//   - Uses dynamic `LOG = (n > 0 ? __lg(n) + 2 : 1)` instead of hardcoded 20.
//   - Self-loops (`u == v`) are skipped; parallel edges work naturally.
//   - Returns `INF` if disconnected or no valid 2nd MST exists.
// ============================================================================

const ll INF = 4e18; // UPDATE: Must exceed max |MST cost| and max |edge weight|

struct Edge {
    int u, v;
    ll w;
    int id;
    bool in_mst = false;

    Edge(int u, int v, ll w, int id = -1) : u(u), v(v), w(w), id(id) {}

    bool operator<(const Edge &other) const {
        return w < other.w;
    }
};

// Problem: Maintain disjoint sets for Kruskal MST construction.
// Idea: Path compression + union by size over 1-based vertices [1..n].
// Traps: 1-based indexing [1..n].
// Complexity: Time O(alpha(N)) amortized per query, Space O(N).
struct DSU {
    vector<int> par, sz;

    DSU(int n = 0) : par(n + 1), sz(n + 1, 1) {
        iota(par.begin(), par.end(), 0);
    }

    int find(int a) {
        return par[a] == a ? a : par[a] = find(par[a]);
    }

    bool unite(int a, int b) {
        a = find(a), b = find(b);
        if (a == b) return false;
        if (sz[b] > sz[a]) swap(a, b);
        par[b] = a;
        sz[a] += sz[b];
        return true;
    }
};

// Problem: Compute the MST, O(log V) path top-2 distinct max edge weights,
//          and the Strict or Non-Strict Second Best MST of a 1-based graph.
// Idea: Build one MST via Kruskal, then precompute binary lifting tables
//       `up[u][i]` (2^i-th ancestor) and `mx[u][i]` (strictly distinct top-1
//       and top-2 edge weights on the jump). By the MST cycle property, every
//       strict or non-strict 2nd MST is reachable by adding one non-MST edge
//       `e` and removing the heaviest edge on the MST path (or strictly 2nd
//       heaviest when `strict == true` and `max1 == e.w`).
// Traps: Always call `build_mst()` then `init_lca()` before querying
//        `get_path_max()` or `get_second_mst()`. If `mst_cost == INF`, the
//        graph is disconnected and `get_second_mst()` returns `INF`.
// Complexity: Time O(E log V), Space O(V log V + E).
struct SMST {
    int n, LOG;
    vector<Edge> edges;
    vector<vector<pair<int, ll>>> adj; // {node, weight}

    vector<int> depth;
    vector<vector<int>> up;
    vector<vector<pair<ll, ll>>> mx; // {max1, strictly_second_max2}

    ll mst_cost = INF;

    SMST(int n, const vector<Edge> &edge_list) : n(n), edges(edge_list) {
        LOG = (n > 0 ? __lg(n) + 2 : 1);
        adj.resize(n + 1);
        depth.assign(n + 1, 0);
        up.assign(n + 1, vector<int>(LOG, 0));
        mx.assign(n + 1, vector<pair<ll, ll>>(LOG, {-INF, -INF}));
    }

    // Merges two pairs to find the strictly distinct Top 1 and Top 2 weights
    pair<ll, ll> merge_max(pair<ll, ll> a, pair<ll, ll> b) const {
        ll m1 = -INF, m2 = -INF;
        ll vals[4] = {a.first, a.second, b.first, b.second};
        for (ll x : vals) {
            if (x == -INF) continue;
            if (x > m1) { m2 = m1; m1 = x; }
            else if (x > m2 && x != m1) { m2 = x; } // Keep strictly distinct
        }
        return {m1, m2};
    }

    void build_mst() {
        adj.assign(n + 1, {});
        depth.assign(n + 1, 0);
        for (auto &e : edges) e.in_mst = false;

        DSU dsu(n);
        sort(edges.begin(), edges.end());
        mst_cost = 0;

        int edge_count = 0;
        for (auto &e : edges) {
            if (dsu.unite(e.u, e.v)) {
                mst_cost += e.w;
                e.in_mst = true;
                adj[e.u].push_back({e.v, e.w});
                adj[e.v].push_back({e.u, e.w});
                edge_count++;
            }
        }
        // Disconnected graph check
        if (edge_count != n - 1) mst_cost = INF;
    }

    void dfs(int node, int par) {
        for (int i = 1; i < LOG; i++) {
            up[node][i] = up[up[node][i - 1]][i - 1];
            mx[node][i] = merge_max(mx[node][i - 1], mx[up[node][i - 1]][i - 1]);
        }
        for (auto &it : adj[node]) {
            int ch = it.first;
            ll w = it.second;
            if (ch == par) continue;
            up[ch][0] = node;
            mx[ch][0] = {w, -INF};
            depth[ch] = depth[node] + 1;
            dfs(ch, node);
        }
    }

    void init_lca() {
        if (mst_cost == INF) return;
        up[1][0] = 1;
        mx[1][0] = {-INF, -INF};
        depth[1] = 0;
        dfs(1, 1);
    }

    // Returns {max_edge, strictly_second_max_edge} on MST path between u and v.
    // Note: `get_path_max(u, v).first` is also the Minimax Path weight in G.
    pair<ll, ll> get_path_max(int u, int v) const {
        if (mst_cost == INF || u == v) return {-INF, -INF};

        pair<ll, ll> res = {-INF, -INF};
        if (depth[u] < depth[v]) swap(u, v);

        int k = depth[u] - depth[v];
        for (int i = 0; i < LOG; i++) {
            if ((k >> i) & 1) {
                res = merge_max(res, mx[u][i]);
                u = up[u][i];
            }
        }
        if (u == v) return res;

        for (int i = LOG - 1; i >= 0; i--) {
            if (up[u][i] != up[v][i]) {
                res = merge_max(res, mx[u][i]);
                res = merge_max(res, mx[v][i]);
                u = up[u][i];
                v = up[v][i];
            }
        }
        res = merge_max(res, mx[u][0]);
        res = merge_max(res, mx[v][0]);
        return res;
    }

    // If strict == true:  returns min spanning tree cost STRICTLY > mst_cost
    // If strict == false: returns min spanning tree cost >= mst_cost (distinct edge set)
    ll get_second_mst(bool strict = true) const {
        if (mst_cost == INF) return INF;
        ll second_mst = INF;

        for (const auto &e : edges) {
            if (e.in_mst || e.u == e.v) continue; // Skip MST edges & self-loops

            pair<ll, ll> path_max = get_path_max(e.u, e.v);

            // On a tie (`path_max.first == e.w`), strict 2nd MST must remove
            // the strictly second heaviest edge on the cycle instead.
            ll edge_to_remove = (strict && path_max.first == e.w)
                                    ? path_max.second
                                    : path_max.first;

            if (edge_to_remove != -INF) {
                second_mst = min(second_mst, mst_cost - edge_to_remove + e.w);
            }
        }
        return second_mst;
    }
};

int main() {
    // 4-cycle of weight 1 with a diagonal chord of weight 2:
    // MST = 3, Non-Strict 2nd MST = 3, Strict 2nd MST = 4
    int n = 4;
    vector<Edge> edge_list;
    edge_list.emplace_back(1, 2, 1, 0);
    edge_list.emplace_back(2, 3, 1, 1);
    edge_list.emplace_back(3, 4, 1, 2);
    edge_list.emplace_back(4, 1, 1, 3);
    edge_list.emplace_back(1, 3, 2, 4);

    SMST graph(n, edge_list);
    graph.build_mst();
    graph.init_lca();

    cout << "MST Cost: " << graph.mst_cost << "\n";
    cout << "Non-Strict 2nd MST: " << graph.get_second_mst(false) << "\n";
    cout << "Strict 2nd MST: " << graph.get_second_mst(true) << "\n";
    cout << "Minimax path (1, 3): " << graph.get_path_max(1, 3).first << "\n";
    return 0;
}
