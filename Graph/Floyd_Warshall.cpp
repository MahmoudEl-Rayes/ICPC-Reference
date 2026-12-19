// ============================================================================
// Floyd-Warshall (All-Pairs Shortest Paths + Negative Cycle Propagation)
// ============================================================================
// When to use:
//   - Dense graphs or all-pairs shortest path queries with V <= 500 (V^3 <= 1.25e8).
//   - Handles negative weights and propagates `-INF` to every pair (u, v) whose
//     path can route through a negative weight cycle.
//   - Also solves transitive closure, minimax/maximin paths, and shortest cycle
//     in directed graphs (keep `dist[i][i] = INF` initially instead of 0).
//
// Complexities (V = vertices):
//   - floyd_warshall: O(V^3)
//   - get_path:       O(V)
//   - Space:          O(V^2)
//
// Indexing & Traps:
//   - 0-BASED indexing `[0..n-1]`.
//   - Caller MUST initialize `dist` before calling `floyd_warshall`:
//       1. `dist[i][j] = INF` for all i, j
//       2. `dist[i][i] = 0` for all i
//       3. For each directed edge (u, v, w): `dist[u][v] = min(dist[u][v], w)`
//          (note: `min` handles parallel edges AND negative self-loops u == v).
//   - `INF = 1e18` must exceed max |simple path weight|; clamping updates with
//     `max(-INF, ...)` prevents 2^N underflow along negative cycles.
//   - In step 3, affected pairs get `dist[i][j] = -INF` and `par[i][j] = -1`.
// ============================================================================

const ll INF = 1e18; // UPDATE: Must exceed max |simple path weight|

// Problem: Compute all-pairs shortest distances `dist[i][j]` and parent table
//          `par[i][j]`, marking all pairs affected by negative cycles as `-INF`.
// Idea: Standard DP over intermediate vertices k = 0..n-1 clamped at `-INF`,
//       followed by a propagation pass: if `dist[k][k] < 0` and k is reachable
//       from i and reaches j, then `dist[i][j] = -INF` and `par[i][j] = -1`.
// Traps: Always initialize parallel edges with `min` so a heavier parallel edge
//        never overwrites a lighter one.
// Complexity: Time O(V^3), Space O(V^2).
void floyd_warshall(int n, vector<vector<ll>> &dist, vector<vector<int>> &par) {
    // 1. Initialize parent matrix
    par.assign(n, vector<int>(n, -1));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (dist[i][j] < INF && i != j) {
                par[i][j] = i;
            }
        }
    }

    // 2. Core Floyd-Warshall DP (clamped at -INF to prevent 2^N underflow)
    for (int k = 0; k < n; k++) {
        for (int i = 0; i < n; i++) {
            if (dist[i][k] >= INF) continue;
            for (int j = 0; j < n; j++) {
                if (dist[k][j] >= INF) continue;
                ll nd = max(-INF, dist[i][k] + dist[k][j]);
                if (nd < dist[i][j]) {
                    dist[i][j] = nd;
                    par[i][j] = par[k][j];
                }
            }
        }
    }

    // 3. Negative cycle propagation: mark all affected (i, j) as -INF
    for (int k = 0; k < n; k++) {
        if (dist[k][k] >= 0) continue;
        for (int i = 0; i < n; i++) {
            if (dist[i][k] >= INF) continue;
            for (int j = 0; j < n; j++) {
                if (dist[k][j] < INF) {
                    dist[i][j] = -INF;
                    par[i][j] = -1;
                }
            }
        }
    }
}

// Problem: Reconstruct a finite shortest path from `u` to `v`.
// Idea: Verify `dist[u][v]` is finite (`-INF < dist[u][v] < INF`), then trace
//       `par[u][cur]` back from `v` to `u` and reverse.
// Traps: Returns {} if unreachable (`>= INF`) or affected by a negative cycle (`<= -INF`).
// Complexity: Time O(V), Space O(V).
vector<int> get_path(int u, int v, const vector<vector<ll>> &dist,
                     const vector<vector<int>> &par) {
    if (dist[u][v] >= INF || dist[u][v] <= -INF) return {};
    if (u == v) return {u};
    if (par[u][v] == -1) return {};

    vector<int> path;
    for (int cur = v; cur != u; cur = par[u][cur]) {
        path.push_back(cur);
    }
    path.push_back(u);
    reverse(path.begin(), path.end());
    return path;
}

int main() {
    int n = 5;
    vector<vector<ll>> dist(n, vector<ll>(n, INF));
    for (int i = 0; i < n; i++) dist[i][i] = 0;

    // Finite path 0 -> 1 -> 2, and negative cycle 3 <-> 4 reachable from 2
    dist[0][1] = 3;
    dist[1][2] = 4;
    dist[0][2] = 10;
    dist[2][3] = 1;
    dist[3][4] = -5;
    dist[4][3] = 2;

    vector<vector<int>> par;
    floyd_warshall(n, dist, par);

    cout << "dist[0][2] = " << dist[0][2] << "\n";
    vector<int> p02 = get_path(0, 2, dist, par);
    cout << "Path 0 -> 2:";
    for (int x : p02) cout << " " << x;
    cout << "\n";

    cout << "dist[0][4] is -INF: " << (dist[0][4] == -INF ? "YES" : "NO") << "\n";
    vector<int> p04 = get_path(0, 4, dist, par);
    cout << "Path 0 -> 4 size (guarded): " << p04.size() << "\n";
    return 0;
}
