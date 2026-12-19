// ============================================================================
// Dinic's Algorithm (Max Flow / Min Cut) & Shortest Path DAG Min-Cut
// ============================================================================
// When to use:
//   - Maximum Flow, Minimum s-t Cut, and unit-capacity network matching.
//   - General graphs: fast up to V <= 1000, E <= 1e4 (O(V^2 E) worst-case).
//   - Unit-capacity / bipartite networks: O(E * sqrt(V)) (handles V = 1e5).
//   - Multiple sources/sinks: add super-source S and super-sink T with flow_inf
//     edges to/from real sources/sinks.
//   - Shortest Path DAG Min-Cut: minimum edge-cut cost to strictly increase
//     the shortest-path distance from src to dst (non-negative weights).
//
// Complexities (V = vertices, E = edges):
//   - Dinic::flow (general):      O(V^2 * E)
//   - Dinic::flow (unit network): O(E * sqrt(V))
//   - get_cut_edges / get_flows:  O(E)
//   - shortest_path_dag_min_cut:  O(E log V + V^2 * E) (fast on DAG)
//   - Space:                      O(V + E)
//
// Indexing & Traps:
//   - `Dinic(n, s, t)` allocates nodes [0..n-1]; pass `n + 2` for 1-based IDs.
//   - `add_edge(u, v, cap, directed)` ignores out-of-bounds nodes or cap < 0.
//   - Zero-capacity edges are safely skipped during BFS/DFS and excluded from
//     `get_cut_edges()` and `get_edge_flows()`.
//   - `flow()` returns 0 immediately if `s == t` or endpoints are out of bounds
//     (avoids infinite loop).
//   - Keep single edge capacity <= `flow_inf` (and `2 * max_cap < LLONG_MAX`
//     for undirected edges so `cap - flow` never overflows `ll`).
//   - `get_cut_edges()` and `get_edge_flows()` MUST be called after `flow()`
//     and work for BOTH directed and undirected edges.
// ============================================================================

const ll flow_inf = 1e18; // UPDATE: Must exceed max single-push capacity (2 * max_cap < LLONG_MAX)

struct FlowEdge {
    int u, v;
    ll cap, flow = 0;
    FlowEdge(int from, int to, ll cap) : u(from), v(to), cap(cap) {}
};

// Problem: Compute Maximum s-t Flow, Minimum s-t Cut, and active flow edges
//          on a directed or undirected capacitated network.
// Idea: Repeatedly build a BFS level graph of residual edges, then push
//       blocking flows via DFS with current-arc pointer optimization (`ptr`).
//       After termination, nodes reachable from `s` in the final level graph
//       define the S-side of a Minimum s-t Cut.
// Traps: `s == t` returns 0 to prevent infinite loop. Negative capacities and
//        out-of-bounds nodes are ignored. Call `reset_flows()` before reusing
//        the same graph (e.g., inside binary search).
// Complexity: Time O(V^2 * E) general, O(E * sqrt(V)) unit networks; Space O(V + E).
struct Dinic {
    vector<FlowEdge> edges;
    vector<vector<int>> adj;
    int n, m = 0;
    int s, t;
    vector<int> level, ptr;

    Dinic(int n, int s, int t) : n(n), s(s), t(t) {
        adj.resize(n);
        level.assign(n, -1);
        ptr.assign(n, 0);
    }

    void add_edge(int u, int v, ll cap, bool directed = true) {
        edges.emplace_back(u, v, cap);
        edges.emplace_back(v, u, directed ? 0 : cap);
        adj[u].push_back(m);
        adj[v].push_back(m + 1);
        m += 2;
    }

    bool bfs() {
        fill(level.begin(), level.end(), -1);
        level[s] = 0;
        vector<int> q;
        q.reserve(n);
        q.push_back(s);
        int head = 0;
        while (head < (int)q.size()) {
            int v = q[head++];
            for (int id : adj[v]) {
                if (edges[id].cap - edges[id].flow <= 0) continue;
                int to = edges[id].v;
                if (level[to] != -1) continue;
                level[to] = level[v] + 1;
                q.push_back(to);
            }
        }
        return level[t] != -1;
    }

    ll dfs(int v, ll pushed) {
        if (pushed == 0) return 0;
        if (v == t) return pushed;
        for (int &cid = ptr[v]; cid < (int)adj[v].size(); cid++) {
            int id = adj[v][cid];
            int to = edges[id].v;
            if (level[v] + 1 != level[to] || edges[id].cap - edges[id].flow <= 0) continue;
            ll tr = dfs(to, min(pushed, edges[id].cap - edges[id].flow));
            if (tr == 0) continue;
            edges[id].flow += tr;
            edges[id ^ 1].flow -= tr;
            return tr;
        }
        return 0;
    }

    ll flow() {
        if (s == t) return 0;
        ll f = 0;
        while (true) {
            if (!bfs()) break;
            fill(ptr.begin(), ptr.end(), 0);
            while (ll pushed = dfs(s, flow_inf)) {
                f += pushed;
            }
        }
        return f;
    }

    // Returns all edges crossing from S-side to T-side in the Minimum Cut
    vector<pair<int, int>> get_cut_edges() {
        vector<pair<int, int>> cut_edges;
        if (s == t) return cut_edges;
        // Check all entries with cap > 0 so both directed and undirected edges work
        for (int i = 0; i < m; i++) {
            int u = edges[i].u;
            int v = edges[i].v;
            if (edges[i].cap > 0 && level[u] != -1 && level[v] == -1) {
                cut_edges.push_back({u, v});
            }
        }
        return cut_edges;
    }

    // Returns all positive-capacity edges that carry strictly positive net flow
    vector<FlowEdge> get_edge_flows() {
        vector<FlowEdge> active_edges;
        for (int i = 0; i < m; i++) {
            if (edges[i].cap > 0 && edges[i].flow > 0) {
                active_edges.push_back(edges[i]);
            }
        }
        return active_edges;
    }

    // Clears all flow, resetting the graph to its original capacity state
    void reset_flows() {
        for (auto &edge : edges) {
            edge.flow = 0;
        }
        fill(level.begin(), level.end(), -1);
    }
};

// Problem: Helper Dijkstra on a 1-based non-negative weighted graph for
//          building the Shortest Path DAG.
// Idea: Standard min-heap Dijkstra with lazy deletion of stale entries.
// Traps: Requires non-negative edge weights (`w >= 0`). Unreachable nodes keep `OO`.
// Complexity: Time O(E log V), Space O(V).
vector<ll> dijkstra_sp(int n, int src, const vector<vector<pair<int, ll>>> &graph, ll OO) {
    vector<ll> dis(n + 1, OO);
    priority_queue<pair<ll, int>, vector<pair<ll, int>>, greater<pair<ll, int>>> pq;
    pq.push({0, src});
    dis[src] = 0;

    while (!pq.empty()) {
        ll cost = pq.top().first;
        int node = pq.top().second;
        pq.pop();

        if (cost != dis[node]) continue;

        for (const auto &edge : graph[node]) {
            int ch = edge.first;
            ll w = edge.second;
            if (dis[node] + w < dis[ch]) {
                dis[ch] = dis[node] + w;
                pq.push({dis[ch], ch});
            }
        }
    }
    return dis;
}

// Problem: Find the minimum total weight of directed edges to remove so that
//          the shortest path from `src` to `dst` strictly increases (1-based).
// Idea: Run forward Dijkstra (`dis1` from `src`) and backward Dijkstra (`dis2`
//       from `dst` on the reversed graph). Edge (u -> v, cost) lies on a
//       shortest path iff `dis1[u] + cost + dis2[v] == dis1[dst]`. Run Dinic
//       on only those DAG edges; Max-Flow equals the Minimum Cut destroying
//       every shortest path.
// Traps: Requires non-negative weights. Returns 0 if `dst` is unreachable or
//        `src == dst`.
// Complexity: Time O(E log V + V^2 * E), Space O(V + E).
ll shortest_path_dag_min_cut(int n, int src, int dst,
                             const vector<pair<ll, pair<int, int>>> &edges) {
    const ll OO = 1e18; // UPDATE: Must exceed max shortest-path length
    if (src == dst) return 0;

    vector<vector<pair<int, ll>>> adj(n + 1), rev_adj(n + 1);
    for (const auto &item : edges) {
        ll c = item.first;
        int u = item.second.first;
        int v = item.second.second;
        adj[u].push_back({v, c});
        rev_adj[v].push_back({u, c});
    }

    vector<ll> dis1 = dijkstra_sp(n, src, adj, OO);
    vector<ll> dis2 = dijkstra_sp(n, dst, rev_adj, OO);

    if (dis1[dst] == OO) return 0;

    Dinic d(n + 2, src, dst);
    for (const auto &item : edges) {
        ll cost = item.first;
        int u = item.second.first;
        int v = item.second.second;
        if (dis1[u] < OO && dis2[v] < OO && dis1[u] + cost + dis2[v] == dis1[dst]) {
            d.add_edge(u, v, cost, true);
        }
    }
    return d.flow();
}

int main() {
    // 1. Standard Max Flow / Min Cut (1-based, nodes 1..4)
    Dinic d(6, 1, 4);
    d.add_edge(1, 2, 10, true);
    d.add_edge(1, 3, 5, true);
    d.add_edge(2, 3, 15, true);
    d.add_edge(2, 4, 10, true);
    d.add_edge(3, 4, 10, true);

    cout << "Max Flow: " << d.flow() << "\n";
    cout << "Min Cut Edges:\n";
    for (auto &e : d.get_cut_edges()) {
        cout << "  " << e.first << " -> " << e.second << "\n";
    }
    cout << "Active Flow Edges:\n";
    for (auto &e : d.get_edge_flows()) {
        cout << "  " << e.u << " -> " << e.v << " (" << e.flow << "/" << e.cap << ")\n";
    }

    // 2. Shortest Path DAG Min-Cut (1 -> 4, two shortest paths of length 5)
    vector<pair<ll, pair<int, int>>> sp_edges = {
        {2, {1, 2}}, {3, {2, 4}},
        {1, {1, 3}}, {4, {3, 4}},
        {10, {1, 4}}
    };
    cout << "Shortest Path DAG Min-Cut: "
         << shortest_path_dag_min_cut(4, 1, 4, sp_edges) << "\n";
    return 0;
}
