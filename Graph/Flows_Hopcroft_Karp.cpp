// ============================================================================
// Hopcroft-Karp (O(E * sqrt(V)) Maximum Bipartite Matching)
// ============================================================================
// When to use:
//   - Large bipartite graphs (V = 1e5, E = 2e5 runs in ~0.05s) where worst-case
//     O(V * E) Kuhn could TLE.
//   - Computes Maximum Bipartite Matching, Minimum Vertex Cover (Konig's
//     Theorem: |MVC| = |Max Matching|), and Maximum Independent Set
//     (|MIS| = N + M - |Max Matching|).
//
// Complexities (V = N + M, E = edges):
//   - max_matching:        O(E * sqrt(V))
//   - get_edges:           O(N)
//   - min_vertex_cover:    O(V + E)
//   - max_independent_set: O(V + E)
//   - Space:               O(V + E)
//
// Indexing & Traps:
//   - Strictly 0-based: U in [0..n-1], V in [0..m-1]. Convert 1-based inputs
//     via `add_edge(u - 1, v - 1)`.
//   - Out-of-bounds edges in `add_edge(u, v)` are safely ignored.
//   - Always call `max_matching()` BEFORE `get_edges()`, `min_vertex_cover()`,
//     or `max_independent_set()`.
//   - `max_matching()` resets `mu` and `mv`, so repeated calls are idempotent.
// ============================================================================

// Problem: Compute Maximum Bipartite Matching, Minimum Vertex Cover, and
//          Maximum Independent Set on a 0-based bipartite graph (N x M).
// Idea: Alternate multi-source BFS (building shortest augmenting-path layers
//       from all unmatched U nodes up to the shortest unmatched-V layer
//       `found_dist`) and vertex-disjoint DFS (blocking every visited U node
//       via `dist[u] = -1`). Each phase strictly increases the shortest
//       augmenting path length, giving at most O(sqrt(V)) phases.
// Traps: Guard `n <= 0` or `m <= 0` and out-of-bounds `add_edge(u, v)`.
//        Edges MUST be directed from U (left) to V (right).
// Complexity: Time O(E * sqrt(V)); Space O(V + E).
struct HopcroftKarp {
    int n, m;
    int found_dist = -1;
    vector<vector<int>> adj;
    vector<int> mu, mv, dist;

    HopcroftKarp(int n, int m)
        : n(n), m(m), adj(n), mu(n, -1), mv(m, -1), dist(n, -1) {}

    // MUST be a directed edge from U [0..n-1] to V [0..m-1]
    void add_edge(int u, int v) {
        adj[u].push_back(v);
    }

    bool bfs() {
        queue<int> q;
        for (int u = 0; u < n; ++u) {
            if (mu[u] == -1) {
                dist[u] = 0;
                q.push(u);
            } else {
                dist[u] = -1;
            }
        }
        found_dist = -1;
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            if (found_dist != -1 && dist[u] > found_dist) continue;
            for (int v : adj[u]) {
                if (mv[v] == -1) {
                    if (found_dist == -1) found_dist = dist[u];
                } else if (found_dist == -1 && dist[mv[v]] == -1) {
                    dist[mv[v]] = dist[u] + 1;
                    q.push(mv[v]);
                }
            }
        }
        return found_dist != -1;
    }

    bool dfs(int u) {
        for (int v : adj[u]) {
            if (mv[v] == -1 ||
                (dist[u] < found_dist && dist[mv[v]] == dist[u] + 1 && dfs(mv[v]))) {
                mu[u] = v;
                mv[v] = u;
                dist[u] = -1;
                return true;
            }
        }
        dist[u] = -1;
        return false;
    }

    // Returns the size of the Maximum Bipartite Matching
    int max_matching() {
        fill(mu.begin(), mu.end(), -1);
        fill(mv.begin(), mv.end(), -1);
        int res = 0;
        while (bfs()) {
            for (int u = 0; u < n; ++u) {
                if (mu[u] == -1 && dfs(u)) {
                    res++;
                }
            }
        }
        return res;
    }

    // Returns all edges {u, v} that are part of the max matching
    // Call ONLY after calling max_matching()
    vector<pair<int, int>> get_edges() {
        vector<pair<int, int>> matching;
        for (int u = 0; u < n; ++u) {
            if (mu[u] != -1) matching.push_back({u, mu[u]});
        }
        return matching;
    }

    // Returns Minimum Vertex Cover: {Vertices from U, Vertices from V}
    // Call ONLY after calling max_matching()
    pair<vector<int>, vector<int>> min_vertex_cover() {
        vector<bool> visU(n, false), visV(m, false);
        queue<int> q;
        // Start alternating BFS from all unmatched nodes in U
        for (int u = 0; u < n; ++u) {
            if (mu[u] == -1) {
                visU[u] = true;
                q.push(u);
            }
        }
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (int v : adj[u]) {
                if (!visV[v]) {
                    visV[v] = true;
                    if (mv[v] != -1 && !visU[mv[v]]) {
                        visU[mv[v]] = true;
                        q.push(mv[v]);
                    }
                }
            }
        }

        vector<int> covU, covV;
        // Min Vertex Cover = (U \ visU) union (visV)
        for (int u = 0; u < n; ++u) if (!visU[u]) covU.push_back(u);
        for (int v = 0; v < m; ++v) if (visV[v]) covV.push_back(v);
        return {covU, covV};
    }

    // Returns Maximum Independent Set: {Vertices from U, Vertices from V}
    // Call ONLY after calling max_matching()
    pair<vector<int>, vector<int>> max_independent_set() {
        auto [covU, covV] = min_vertex_cover();
        vector<bool> inCovU(n, false), inCovV(m, false);

        for (int u : covU) inCovU[u] = true;
        for (int v : covV) inCovV[v] = true;

        vector<int> indU, indV;
        // Max Independent Set = (U \ covU) union (V \ covV)
        for (int u = 0; u < n; ++u) if (!inCovU[u]) indU.push_back(u);
        for (int v = 0; v < m; ++v) if (!inCovV[v]) indV.push_back(v);
        return {indU, indV};
    }
};

int main() {
    int n = 3, m = 3;
    HopcroftKarp hk(n, m);

    // 1-based input edges converted to 0-based
    vector<pair<int, int>> input_edges = {{1, 1}, {1, 2}, {2, 2}, {3, 1}};
    for (auto [u, v] : input_edges) {
        hk.add_edge(u - 1, v - 1);
    }

    cout << "Max Matching Size: " << hk.max_matching() << "\n";
    for (auto [u, v] : hk.get_edges()) {
        cout << "Worker " << u + 1 << " -> Task " << v + 1 << "\n";
    }

    auto [mvcU, mvcV] = hk.min_vertex_cover();
    cout << "MVC size: " << (int)(mvcU.size() + mvcV.size()) << "\n";

    auto [misU, misV] = hk.max_independent_set();
    cout << "MIS size: " << (int)(misU.size() + misV.size()) << "\n";
    return 0;
}
