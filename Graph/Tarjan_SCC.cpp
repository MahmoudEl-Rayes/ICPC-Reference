// ============================================================================
// Tarjan's Strongly Connected Components (SCC) & Condensation DAG
// ============================================================================
// When to use:
//   - Partition a directed graph into Strongly Connected Components (SCCs) and
//     compress them into a duplicate-free Directed Acyclic Graph (DAG).
//   - DAG DP on cyclic directed graphs (e.g., max coins / longest walk):
//     Tarjan produces SCCs in REVERSE topological order (`sccs[0]` is a sink,
//     every DAG edge `u -> v` has `u > v`), so DP runs directly in `0..C-1`
//     without a separate topological sort.
//   - Min edges to make a directed graph strongly connected: if `C == 1`,
//     answer is 0; otherwise `max(sources, sinks)` in the condensation DAG.
//
// Complexities (V = vertices, E = edges):
//   - get_scc_and_dag: O(V + E log E) due to DAG edge deduplication
//                      (O(V + E) if duplicate DAG edges are allowed)
//   - Space:           O(V + E)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]` (`adj` must have size >= `n + 1`).
//   - SCC IDs `comp_id[u]` are 0-BASED in `[0 .. sccs.size() - 1]`.
//   - Multiple edges between two SCCs are deduplicated via sort + unique so
//     in-degrees/out-degrees and DP transitions in `dag` are exact.
//   - Self-loops and parallel edges within an SCC are handled safely and never
//     appear as self-loops in `dag`.
//   - Safe for `n == 0`, disconnected graphs, and multiple test cases.
// ============================================================================

vector<vector<int>> adj; // Populate 1-based directed graph [1..n] before calling
vector<vector<int>> sccs, dag;
vector<int> dfn, low, comp_id, in_stack;
stack<int> stk;
int timer_scc;

// Problem: Tarjan DFS step computing discovery time `dfn`, lowest reachable
//          in-stack discovery time `low`, and extracting each SCC at its root.
// Idea: Maintain the active DFS stack (`in_stack`). Update `low[u]` on tree
//       edges via `low[v]` and on back/cross edges to in-stack nodes via
//       `dfn[v]`. When `low[u] == dfn[u]`, pop stack up to `u` to form an SCC.
// Traps: Must check `in_stack[v]` (not just `dfn[v] > 0`); cross edges to
//        already-finished SCCs must be ignored.
// Complexity: Time O(V + E), Space O(V).
void dfs_scc(int u) {
    dfn[u] = low[u] = ++timer_scc;
    stk.push(u);
    in_stack[u] = 1;

    for (int v : adj[u]) {
        if (!dfn[v]) {
            dfs_scc(v);
            low[u] = min(low[u], low[v]);
        } else if (in_stack[v]) {
            // Edge pointing to a node currently on the stack (same SCC)
            low[u] = min(low[u], dfn[v]);
        }
    }

    // u is the root of an SCC
    if (low[u] == dfn[u]) {
        sccs.push_back({});
        int id = (int)sccs.size() - 1;
        int v;
        do {
            v = stk.top();
            stk.pop();
            in_stack[v] = 0;
            sccs.back().push_back(v);
            comp_id[v] = id;
        } while (v != u);
    }
}

// Problem: Compute all SCCs of the 1-based directed graph `adj` on `1..n` and
//          build the deduplicated condensation DAG in reverse topological order.
// Idea: Reset all globals, run `dfs_scc` from every unvisited node `1..n`,
//       add inter-SCC edges `comp_id[u] -> comp_id[v]` where `comp_id[u] != comp_id[v]`,
//       and sort + unique each adjacency list of `dag`.
// Traps: Remember `sccs` is in REVERSE topological order (`u -> v` implies `u > v`).
// Complexity: Time O(V + E log E), Space O(V + E).
void get_scc_and_dag(int n) {
    // 1. Reset global state for multiple test cases
    timer_scc = 0;
    sccs.clear();
    dag.clear();
    while (!stk.empty()) stk.pop();

    dfn.assign(n + 1, 0);
    low.assign(n + 1, 0);
    comp_id.assign(n + 1, -1);
    in_stack.assign(n + 1, 0);

    // 2. Run Tarjan across all components
    for (int i = 1; i <= n; i++) {
        if (!dfn[i]) dfs_scc(i);
    }

    // 3. Build the condensed DAG
    dag.assign(sccs.size(), vector<int>());
    for (int u = 1; u <= n; u++) {
        for (int v : adj[u]) {
            if (comp_id[u] != comp_id[v]) {
                dag[comp_id[u]].push_back(comp_id[v]);
            }
        }
    }

    // Remove duplicate edges between the same pair of SCCs
    for (auto &edges : dag) {
        sort(edges.begin(), edges.end());
        edges.erase(unique(edges.begin(), edges.end()), edges.end());
    }
}

int main() {
    // Directed graph: cycle {1,2,3} -> cycle {4,5} (with duplicate cross edges) -> {6}
    int n = 6;
    adj.assign(n + 1, {});
    adj[1] = {2, 4};
    adj[2] = {3, 5};
    adj[3] = {1};
    adj[4] = {5, 6};
    adj[5] = {4, 6};
    adj[6] = {6}; // Self-loop

    get_scc_and_dag(n);

    cout << "Number of SCCs: " << sccs.size() << "\n";
    for (int i = 0; i < (int)sccs.size(); i++) {
        cout << "SCC " << i << ":";
        for (int u : sccs[i]) cout << " " << u;
        cout << " | DAG out:";
        for (int nxt : dag[i]) cout << " " << nxt;
        cout << "\n";
    }
    return 0;
}
