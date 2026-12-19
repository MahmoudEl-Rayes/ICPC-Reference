// ============================================================================
// Topological Sort (Level-by-Level Kahn's Algorithm & Lex-Min/Max Variant)
// ============================================================================
// When to use / Choosing a variant:
//   - Plain `queue<int>` (Level-by-Level, O(V + E)) [DEFAULT]:
//       * Fastest linear time when ANY valid topological order suffices.
//       * Processes all same-level (simultaneously ready) nodes together via
//         `sz = q.size()`.
//       * Number of outer while-loop iterations = minimum number of parallel
//         levels/rounds = vertex count of the longest path in the DAG.
//   - `priority_queue` (O((V + E) log V)):
//       * Use `priority_queue<int, vector<int>, greater<int>>` when the
//         problem requires the lexicographically SMALLEST valid ordering.
//       * Use `priority_queue<int>` when the problem requires the
//         lexicographically LARGEST valid ordering.
//       * Replace `q.front()` with `q.top()` (you can also drop the `sz` loop).
//   - Both variants detect directed cycles (including self-loops).
//
// Complexities (V = vertices, E = edges):
//   - Plain `queue<int>`:    O(V + E)
//   - With `priority_queue`: O((V + E) log V)
//   - Space:                 O(V + E)
//
// Indexing & Traps:
//   - 1-BASED indexing `[1..n]` (`adj` must have size >= `n + 1`).
//   - Returns empty vector `{}` if the graph contains ANY directed cycle
//     (including self-loops `u -> u`).
//   - Parallel edges are handled naturally (each copy increments `inDeg[v]`
//     once and decrements it once when `u` is processed).
//   - Always check `topo.empty()` (for `n >= 1`) to detect a cycle vs DAG.
//   - Unique topological order exists iff `q.size() == 1` at every step.
// ============================================================================

// Problem: Find a valid topological ordering of a 1-based directed graph on
//          vertices `1..n` level by level, or detect a directed cycle.
// Idea: Compute in-degrees of all vertices and push every 0-in-degree vertex
//       into a FIFO queue. Each outer iteration freezes `sz = q.size()` to
//       process one entire topological level together; decrementing `inDeg[v]`
//       pushes newly unlocked vertices to the back for the next level.
//       If fewer than `n` vertices are emitted, a directed cycle exists.
// Traps: Plain `queue` does NOT give lex-min order (e.g., n = 3, edge 2 -> 1
//        gives [2, 3, 1] instead of [2, 1, 3]). Swap to min-heap `priority_queue`
//        (and `q.front()` -> `q.top()`) for lex-min; `topo.empty()` means cycle
//        for `n >= 1`.
// Complexity: Time O(V + E), Space O(V).
vector<int> topo_sort(int n, const vector<vector<int>> &adj) {
    vector<int> inDeg(n + 1, 0);
    for (int u = 1; u <= n; ++u) {
        for (int v : adj[u]) ++inDeg[v];
    }

    // Swap to priority_queue<int, vector<int>, greater<int>> (Lex-Min) or priority_queue<int> (Lex-Max), and q.front() -> q.top()
    queue<int> q;
    for (int node = 1; node <= n; ++node) {
        if (inDeg[node] == 0) q.push(node);
    }

    vector<int> topo;
    topo.reserve(n);

    while (!q.empty()) {
        int sz = (int)q.size();
        while (sz--) {
            // All nodes popped in this inner loop belong to the same level
            int u = q.front();
            q.pop();
            topo.push_back(u);

            for (int v : adj[u]) {
                if (--inDeg[v] == 0) q.push(v);
            }
        }
    }

    if ((int)topo.size() != n) return {}; // Cycle detected (not a DAG)
    return topo;
}

int main() {
    // Example 1: DAG (1 -> 2, 1 -> 3, 2 -> 4, 3 -> 4; levels: {1}, {2,3}, {4})
    int n = 4;
    vector<vector<int>> adj(n + 1);
    adj[1].push_back(2);
    adj[1].push_back(3);
    adj[2].push_back(4);
    adj[3].push_back(4);

    vector<int> order = topo_sort(n, adj);
    if (order.empty()) {
        cout << "Cycle detected\n";
    } else {
        cout << "TopoSort:";
        for (int u : order) cout << " " << u;
        cout << "\n";
    }

    // Example 2: Directed cycle (1 -> 2 -> 1)
    vector<vector<int>> cyc(3);
    cyc[1].push_back(2);
    cyc[2].push_back(1);
    cout << "Cycle graph result empty: "
         << (topo_sort(2, cyc).empty() ? "YES" : "NO") << "\n";
    return 0;
}
