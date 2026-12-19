// ============================================================================
// Game Theory: Green Hackenbush on General Graphs (Colon + Fusion Principles)
// ============================================================================
// When to use:
//   - Two players alternate cutting any edge of an undirected multigraph
//     attached to one or more "ground" vertices. Any subgraph disconnected
//     from the ground falls away. Normal play: last player to move wins.
//   - Supports arbitrary cycles, parallel edges, self-loops, multiple ground
//     vertices, and disconnected components.
//
// Theory:
//   - Colon Principle: A subgraph attached via a single bridge has
//     `SG = SG(subgraph) + 1`.
//   - Fusion Principle: Any 2-edge-connected component (cycle / parallel edges)
//     contracts to a single vertex; each cycle edge becomes a self-loop (`SG = 1`).
//     Thus a 2-ECC with `E` edges contributes `E % 2` via XOR.
//   - Single-pass Tarjan DFS computes bridges and applies both principles in
//     one pass without explicitly building the block-bridge tree.
//
// Complexities (N = vertices, M = edges):
//   - dfs:   O(N + M)
//   - Space: O(N + M)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]`. Merge all ground vertices into `root`.
//   - SELF-LOOP TRAP: NEVER XOR self-loops globally at root! A self-loop `(u, u)`
//     must be pushed ONCE into `g[u]` (`g[u].push_back(u)`) so:
//       1. If `u` is attached via a bridge, the self-loop is included BEFORE `+1`.
//       2. If `u` is disconnected from ground, `dfs(root)` ignores it (`SG = 0`).
//   - PARALLEL EDGES TRAP: Skip ONLY the first occurrence of parent `pre`
//     (`skipped_par`), so parallel edges to `pre` act as back-edges.
//   - Reset `g[1..n]`, `low[1..n]`, `dis[1..n]`, `ground[1..n]`, and `T = 0`
//     between test cases. Guard `n <= 0 || n >= N`.
// ============================================================================

const int N = 300009; // UPDATE: max number of vertices + 9

vector<int> g[N];
int n, T, low[N], dis[N];
int ground[N]; // Set ground[u] = 1 for every ground vertex

// Problem: Reset all global arrays for a new test case of `sz` vertices.
// Idea: Clear adjacency lists `g[1..sz]` and zero `low`, `dis`, `ground`, `T`.
// Traps: Call before each test case.
// Complexity: Time O(N), Space O(1).
void reset_graph(int sz) {
    T = 0;
    n = sz;
    for (int i = 1; i <= n; i++) {
        g[i].clear();
        low[i] = dis[i] = ground[i] = 0;
    }
}

// Problem: Add an undirected edge `(u, v)` after merging ground nodes into `root`.
// Idea: Remap any ground endpoint to `root`. Store self-loops `(u == v)` ONCE
//       in `g[u]` so `dfs` counts them at `u`'s exact bridge depth and ignores
//       disconnected vertices.
// Traps: Set all `ground[i] = 1` BEFORE calling `add_edge`.
// Complexity: Time O(1), Space O(1).
void add_edge(int u, int v, int root = 1) {
    if (ground[u]) u = root;
    if (ground[v]) v = root;
    if (u == v) {
        g[u].push_back(u);
    } else {
        g[u].push_back(v);
        g[v].push_back(u);
    }
}

// Problem: Compute the Green Hackenbush Sprague-Grundy value of the component
//          connected to `u` using Tarjan bridges + Colon/Fusion principles.
// Idea: Every edge `(a, b)` with `dis[a] <= dis[b]` (including self-loops) is
//       XORed with 1 in the second loop at `a`. For a tree edge `(u, v)`:
//       - If bridge (`low[v] > dis[u]`): XOR `(1 + res) ^ 1` so the final `^ 1`
//         cancels and yields `1 + res` (Colon Principle).
//       - Otherwise (same 2-ECC): XOR `res` so the final `^ 1` counts the edge
//         as a self-loop in the contracted cycle (Fusion Principle).
// Traps: Uses `skipped_par` so parallel edges to `pre` are detected as back-edges.
// Complexity: Time O(N + M), Space O(N).
int dfs(int u, int pre = 0) {
    dis[u] = low[u] = ++T;
    int ans = 0;
    bool skipped_par = false;

    for (int v : g[u]) {
        if (v == pre && !skipped_par) {
            skipped_par = true;
            continue;
        }

        if (dis[v] == 0) { // Tree edge
            int res = dfs(v, u);
            low[u] = min(low[u], low[v]);

            if (low[v] > dis[u]) {
                // Bridge (Colon Principle): cancels with the `^ 1` below -> (1 + res)
                ans ^= (1 + res) ^ 1;
            } else {
                // Cycle / 2-ECC edge (Fusion Principle): counts as self-loop below
                ans ^= res;
            }
        } else { // Back-edge, parallel edge to parent, or self-loop
            low[u] = min(low[u], dis[v]);
        }
    }

    // Count every incident edge going down (tree, non-tree, parallel, self-loop)
    for (int v : g[u]) {
        if (v != pre && dis[u] <= dis[v]) {
            ans ^= 1;
        }
    }

    return ans;
}

int main() {
    // Example: ground = 1, bridge (1-2), self-loop (2-2), 3-cycle (1-3-4-1)
    // Bridge + self-loop at 2 -> SG = 1 + 1 = 2; 3-cycle at 1 -> SG = 1;
    // Total SG = 2 ^ 1 = 3 -> Alice (First) wins.
    int nodes = 4;
    reset_graph(nodes);
    int root = 1;
    ground[root] = 1;

    add_edge(1, 2, root);
    add_edge(2, 2, root);
    add_edge(1, 3, root);
    add_edge(3, 4, root);
    add_edge(4, 1, root);

    int ans = dfs(root);
    cout << "Graph SG = " << ans << " -> "
         << (ans ? "Alice" : "Bob") << "\n";

    reset_graph(nodes);
    return 0;
}
