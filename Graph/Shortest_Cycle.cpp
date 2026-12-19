// ============================================================================
// Shortest Simple Cycle (Graph Girth) in Undirected Graphs
// ============================================================================
// When to use:
//   - Unweighted undirected graph girth (min edges in a simple cycle):
//     O(V * (V + E)), practical for V <= 3000, E <= 5000.
//   - Weighted undirected graph girth with NON-NEGATIVE weights (w >= 0):
//     O(V * E log V), practical for V <= 500..1000.
//   - For directed graphs, run BFS/Dijkstra from each node s and minimize
//     `dist[u] + w(u, s)` over edges entering s (or use Floyd-Warshall).
//
// Complexities (V = vertices, E = edges):
//   - bfs_shortest_cycle:         O(V + E)
//   - get_global_unweighted_girth: O(V * (V + E))
//   - dijkstra_shortest_cycle:    O(E log V)
//   - get_global_weighted_girth:  O(V * E log V)
//   - Space:                      O(V + E)
//
// Indexing & Traps:
//   - 1-BASED indexing `[1..n]`.
//   - Weighted version REQUIRES all edge weights `w >= 0`.
//   - `dijkstra_shortest_cycle(s)` alone can return a non-simple closed walk
//     if the shortest cycle does not contain `s`; ALWAYS take the minimum over
//     all `s` in `1..n` (`get_global_weighted_girth`) for true global girth.
//   - Tracking `parent_edge` (unique edge ID) instead of parent vertex handles
//     parallel edges and self-loops accurately without skipping multi-edges.
//   - Returns `INF_INT` / `INF_LL` if the graph is acyclic (a forest).
// ============================================================================

const int INF_INT = 1e9; // UPDATE: Must exceed V
const ll INF_LL = 1e18;  // UPDATE: Must exceed max cycle weight

// Problem: Find the shortest simple cycle (girth) in an undirected unweighted
//          or non-negative weighted graph.
// Idea: From each start node `s`, build the shortest-path tree (BFS or
//       Dijkstra). Every non-tree edge (u, v, w) closes a walk through `s` of
//       cost `dist[u] + dist[v] + w`. Taking the minimum over all `s` in 1..n
//       is guaranteed to evaluate a true simple minimum-weight cycle.
// Traps: Weighted version requires all weights `w >= 0`.
// Complexity: Unweighted O(V * (V + E)), Weighted O(V * E log V), Space O(V + E).
struct UndirectedGirth {
    int n, uw_edge_cnt, w_edge_cnt;
    vector<vector<pair<int, int>>> adj_unweighted;    // {to, edge_id}
    vector<vector<tuple<int, ll, int>>> adj_weighted; // {to, weight, edge_id}

    UndirectedGirth(int _n = 0) { init(_n); }

    void init(int _n) {
        n = _n;
        uw_edge_cnt = w_edge_cnt = 0;
        adj_unweighted.assign(n + 1, {});
        adj_weighted.assign(n + 1, {});
    }

    void add_unweighted_edge(int u, int v) {
        int id = uw_edge_cnt++;
        adj_unweighted[u].push_back({v, id});
        if (u != v) adj_unweighted[v].push_back({u, id});
    }

    void add_weighted_edge(int u, int v, ll w) {
        int id = w_edge_cnt++;
        adj_weighted[u].push_back({v, w, id});
        if (u != v) adj_weighted[v].push_back({u, w, id});
    }

    // Unweighted BFS from `start`: O(V + E)
    int bfs_shortest_cycle(int start) {
        vector<int> dist(n + 1, INF_INT);
        vector<int> parent_edge(n + 1, -1);
        queue<int> q;

        dist[start] = 0;
        q.push(start);
        int mn_cycle = INF_INT;

        while (!q.empty()) {
            int u = q.front();
            q.pop();

            for (auto &edge : adj_unweighted[u]) {
                int v = edge.first;
                int id = edge.second;
                if (dist[v] == INF_INT) {
                    dist[v] = dist[u] + 1;
                    parent_edge[v] = id;
                    q.push(v);
                } else if (parent_edge[u] != id) {
                    // Non-tree edge detected: cycle length is dist[u] + dist[v] + 1
                    mn_cycle = min(mn_cycle, dist[u] + dist[v] + 1);
                }
            }
        }
        return mn_cycle;
    }

    // Global shortest cycle in an unweighted undirected graph: O(V * (V + E))
    int get_global_unweighted_girth() {
        int ans = INF_INT;
        for (int i = 1; i <= n; i++) {
            ans = min(ans, bfs_shortest_cycle(i));
        }
        return ans;
    }

    // Weighted Dijkstra from `start`: O(E log V), requires non-negative weights
    ll dijkstra_shortest_cycle(int start) {
        vector<ll> dist(n + 1, INF_LL);
        vector<int> parent_edge(n + 1, -1);
        priority_queue<pair<ll, int>, vector<pair<ll, int>>, greater<pair<ll, int>>> pq;

        dist[start] = 0;
        pq.push({0, start});
        ll mn_cycle = INF_LL;

        while (!pq.empty()) {
            auto [d, u] = pq.top();
            pq.pop();
            if (d > dist[u]) continue;

            for (auto &edge : adj_weighted[u]) {
                int v = get<0>(edge);
                ll w = get<1>(edge);
                int id = get<2>(edge);

                if (dist[u] + w < dist[v]) {
                    dist[v] = dist[u] + w;
                    parent_edge[v] = id;
                    pq.push({dist[v], v});
                } else if (parent_edge[u] != id && dist[v] < INF_LL) {
                    // Non-tree edge detected: candidate cycle cost
                    mn_cycle = min(mn_cycle, dist[u] + dist[v] + w);
                }
            }
        }
        return mn_cycle;
    }

    // Global shortest cycle in a weighted undirected graph: O(V * E log V)
    ll get_global_weighted_girth() {
        ll ans = INF_LL;
        for (int i = 1; i <= n; i++) {
            ans = min(ans, dijkstra_shortest_cycle(i));
        }
        return ans;
    }
};

int main() {
    // 1. Unweighted Graph (Triangle 1-2-3 -> Girth = 3)
    UndirectedGirth unweighted_graph(3);
    unweighted_graph.add_unweighted_edge(1, 2);
    unweighted_graph.add_unweighted_edge(2, 3);
    unweighted_graph.add_unweighted_edge(3, 1);

    int uw_girth = unweighted_graph.get_global_unweighted_girth();
    cout << "Unweighted Shortest Cycle: "
         << (uw_girth == INF_INT ? -1 : uw_girth) << "\n";

    // 2. Weighted Graph (Triangle = 30, Square 3-4-5-6-3 = 8 -> Girth = 8)
    UndirectedGirth weighted_graph(6);
    weighted_graph.add_weighted_edge(1, 2, 10);
    weighted_graph.add_weighted_edge(2, 3, 10);
    weighted_graph.add_weighted_edge(3, 1, 10);

    weighted_graph.add_weighted_edge(3, 4, 2);
    weighted_graph.add_weighted_edge(4, 5, 2);
    weighted_graph.add_weighted_edge(5, 6, 2);
    weighted_graph.add_weighted_edge(6, 3, 2);

    ll w_girth = weighted_graph.get_global_weighted_girth();
    cout << "Weighted Shortest Cycle: "
         << (w_girth == INF_LL ? -1 : w_girth) << "\n";
    return 0;
}
