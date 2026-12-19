// ============================================================================
// Bellman-Ford Suite (SSSP, Negative Cycle Extraction & Difference Constraints)
// ============================================================================
// When to use:
//   - Single-source shortest paths with negative edge weights (V * E <= 2e7).
//   - Detecting and extracting ANY negative weight cycle across all components.
//   - Solving systems of difference constraints (x_v - x_u <= w).
//   - If all weights are non-negative, use Dijkstra instead (O(E log V)).
//
// Complexities (V = vertices, E = edges):
//   - bellman_ford:           O(V * E)
//   - get_path:               O(V)
//   - find_negative_cycle:    O(V * E)
//   - difference_constraints: O(V * E)
//   - Space:                  O(V + E)
//
// Indexing & Traps:
//   - `bellman_ford` and `find_negative_cycle` support BOTH 0-based [0..n-1]
//     and 1-based [1..n] nodes (do NOT mix node 0 and node n in the same graph).
//   - `difference_constraints` uses 1-based variables [1..variables_count] and
//     reserves node 0 as the dummy super-source.
//   - `INF = 1e18` must exceed max |simple path weight|; clamping updates with
//     `max(-INF, ...)` prevents `ll` underflow on negative cycles.
// ============================================================================

const ll INF = 1e18; // UPDATE: Must exceed max |simple path weight|

struct Edge {
    int u, v;
    ll w;
};

// Problem: Compute single-source shortest paths from `src` with negative
//          weights and detect whether any negative cycle is reachable from `src`.
// Idea: Relax all edges up to n - 1 times (early-exiting if a phase makes no
//       update) clamping distances at `-INF`. A Phase-V pass detects any
//       reachable negative cycle.
// Traps: Only detects negative cycles REACHABLE from `src`; use
//        `find_negative_cycle` to check the entire graph.
// Complexity: Time O(V * E), Space O(V).
bool bellman_ford(int n, const vector<Edge> &edges, int src,
                  vector<ll> &dist, vector<int> &prev) {
    dist.assign(n + 1, INF);
    prev.assign(n + 1, -1);
    dist[src] = 0;

    // Run V - 1 relaxation phases
    for (int i = 0; i < n - 1; i++) {
        bool relaxed = false;
        for (const auto &e : edges) {
            if (dist[e.u] == INF) continue;
            ll nd = max(-INF, dist[e.u] + e.w);
            if (nd < dist[e.v]) {
                dist[e.v] = nd;
                prev[e.v] = e.u;
                relaxed = true;
            }
        }
        if (!relaxed) break;
    }

    // Phase V: Check for reachable negative weight cycles
    for (const auto &e : edges) {
        if (dist[e.u] != INF && dist[e.u] + e.w < dist[e.v]) {
            return false;
        }
    }
    return true;
}

// Problem: Reconstruct the shortest path from `src` to `dest` after
//          `bellman_ford` succeeds.
// Idea: Walk backwards along `prev` from `dest` until `-1`, then reverse.
// Traps: Returns {} if `dest` is unreachable (`dist[dest] >= INF`).
// Complexity: Time O(V), Space O(V).
vector<int> get_path(int dest, const vector<int> &prev, const vector<ll> &dist) {
    if (dist[dest] >= INF) return {};

    vector<int> path;
    for (int cur = dest; cur != -1; cur = prev[cur]) {
        path.push_back(cur);
    }
    reverse(path.begin(), path.end());
    return path;
}

// Problem: Find ANY negative weight cycle anywhere in a directed graph,
//          including disconnected components.
// Idea: Initialize all `dist[i] = 0` (implicit 0-weight super-source to every
//       node) and run n relaxation phases. If phase n updates `last_updated`,
//       walk `prev` back n steps to enter the cycle strictly, then trace it.
// Traps: Returned cycle repeats its start node at the end: `[v0, v1, ..., v0]`.
//        Returns {} if no negative cycle exists.
// Complexity: Time O(V * E), Space O(V).
vector<int> find_negative_cycle(int n, const vector<Edge> &edges) {
    vector<ll> dist(n + 1, 0);
    vector<int> prev(n + 1, -1);
    int last_updated = -1;

    // Run V relaxation phases
    for (int i = 0; i < n; i++) {
        last_updated = -1;
        for (const auto &e : edges) {
            if (dist[e.u] + e.w < dist[e.v]) {
                dist[e.v] = max(-INF, dist[e.u] + e.w);
                prev[e.v] = e.u;
                last_updated = e.v;
            }
        }
        if (last_updated == -1) break;
    }

    if (last_updated == -1) return {};

    // Walk back n times to guarantee `y` lies strictly inside the negative cycle
    int y = last_updated;
    for (int i = 0; i < n; i++) y = prev[y];

    // Extract the cycle in forward edge order
    vector<int> cycle;
    for (int cur = y; ; cur = prev[cur]) {
        cycle.push_back(cur);
        if (cur == y && (int)cycle.size() > 1) break;
    }
    reverse(cycle.begin(), cycle.end());
    return cycle;
}

// Problem: Solve a system of difference constraints `x_v - x_u <= w` for
//          1-based variables `1..variables_count`.
// Idea: Each constraint `x_v - x_u <= w` maps to directed edge `u -> v` of
//       weight `w`. Add dummy node 0 with 0-weight edges `0 -> i` for all i
//       and run `bellman_ford` from 0; any negative cycle implies contradiction.
// Traps: Returns {} if a contradiction exists. Valid assignments are in
//        `res[1..variables_count]`.
// Complexity: Time O(V * E), Space O(V + E).
vector<ll> difference_constraints(int variables_count, vector<Edge> edges) {
    // Dummy node 0 reaches all variables with weight 0 (forces x_i <= 0)
    for (int i = 1; i <= variables_count; i++) {
        edges.push_back({0, i, 0});
    }

    vector<ll> dist;
    vector<int> prev;
    if (!bellman_ford(variables_count + 1, edges, 0, dist, prev)) {
        return {};
    }

    dist.resize(variables_count + 1);
    return dist;
}

// Problem: Parse string-named difference constraints `x1 x2 w` (`x1 - x2 <= w`)
//          from stdin, solve them, and print a feasible assignment.
// Idea: Compress variable names to 1-based IDs, add edge `id[x2] -> id[x1]`
//       with weight `w`, and delegate to `difference_constraints`.
// Traps: Edge direction is `x2 -> x1` (NOT `x1 -> x2`) for `x1 - x2 <= w`.
// Complexity: Time O(V * E), Space O(V + E).
void solve_string_difference_constraints() {
    int m;
    if (!(cin >> m)) return;

    unordered_map<string, int> id;
    vector<string> name_of;
    name_of.push_back(""); // Pad index 0 for 1-based IDs

    int cnt = 1;
    vector<Edge> edges;

    while (m--) {
        string x1, x2;
        ll w;
        if (!(cin >> x1 >> x2 >> w)) break;

        if (id.find(x1) == id.end()) {
            id[x1] = cnt++;
            name_of.push_back(x1);
        }
        if (id.find(x2) == id.end()) {
            id[x2] = cnt++;
            name_of.push_back(x2);
        }
        edges.push_back({id[x2], id[x1], w});
    }

    int variables_count = cnt - 1;
    vector<ll> result = difference_constraints(variables_count, edges);

    if (result.empty()) {
        cout << "No Solution (Contradiction Detected)\n";
    } else {
        for (int i = 1; i <= variables_count; i++) {
            cout << name_of[i] << " = " << result[i] << "\n";
        }
    }
}

int main() {
    // 1. Shortest path with negative edges (no negative cycle)
    int n = 4;
    vector<Edge> edges = {
        {1, 2, 4},
        {1, 3, 5},
        {3, 2, -2},
        {2, 4, 3}
    };
    vector<ll> dist;
    vector<int> prev;
    bool ok = bellman_ford(n, edges, 1, dist, prev);
    cout << "No reachable neg cycle: " << (ok ? "YES" : "NO")
         << ", dist[4] = " << dist[4] << "\n";

    vector<int> path = get_path(4, prev, dist);
    cout << "Path 1 -> 4:";
    for (int v : path) cout << " " << v;
    cout << "\n";

    // 2. Negative cycle detection & extraction
    vector<Edge> cyc_edges = {
        {1, 2, 2},
        {2, 3, -5},
        {3, 1, 1}
    };
    vector<int> cyc = find_negative_cycle(3, cyc_edges);
    cout << "Negative cycle:";
    for (int v : cyc) cout << " " << v;
    cout << "\n";

    // 3. Difference constraints: x2 - x1 <= 3, x3 - x2 <= -1, x1 - x3 <= 0
    vector<Edge> dc = {{1, 2, 3}, {2, 3, -1}, {3, 1, 0}};
    vector<ll> sol = difference_constraints(3, dc);
    cout << "Diff constraints:";
    for (int i = 1; i <= 3; i++) cout << " x" << i << "=" << sol[i];
    cout << "\n";
    return 0;
}
