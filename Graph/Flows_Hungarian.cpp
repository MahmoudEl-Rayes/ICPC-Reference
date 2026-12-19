// ============================================================================
// Hungarian Algorithm (Minimum Weight Bipartite Matching / Assignment Problem)
// ============================================================================
// When to use:
//   - Assign each of N workers to a distinct job among M jobs (N <= M) to
//     MINIMIZE total cost (`sum_i a[i][ans[i]]`).
//   - Fast up to N, M <= 500 (O(N^2 * M) worst-case, very low constant).
//   - Maximization (Max Profit): negate all entries (`-a[i][j]`), run
//     `hungarian`, and negate the returned cost (`-res.first`).
//   - More workers than jobs (N > M): transpose the matrix so rows <= cols
//     before calling `hungarian`.
//   - Forbidden assignments (incomplete graph): set `a[i][j] = 1e12` (NOT
//     `1e18` so potentials and total cost `N * 1e12` never overflow `ll`).
//
// Complexities (N = workers/rows, M = jobs/cols, N <= M):
//   - hungarian: O(N^2 * M)
//   - Space:     O(N + M) auxiliary space
//
// Indexing & Traps:
//   - Input matrix `a` is 0-based of size N x M (workers 0..N-1, jobs 0..M-1).
//   - Returned `ans` is 0-based of size N where `ans[i]` is the job in
//     [0..M-1] assigned to worker `i`.
//   - Internally uses 1-based arrays with dummy job 0 (`-v[0]` stores the exact
//     optimal cost).
//   - Handles negative edge costs natively.
//   - Guards empty matrix (`{0, {}}`), empty columns, ragged rows, and `N > M`
//     (returns `{INF, {}}` instead of infinite-looping).
// ============================================================================

const ll INF = 4e18; // UPDATE: Must exceed max reduced edge cost; use 1e12 for forbidden edges

// Problem: Given an N x M cost matrix `a` (N <= M, 0-based), assign each row
//          `i` to a distinct column `ans[i]` minimizing `sum a[i][ans[i]]`.
// Idea: Maintain dual potentials `u[1..N]`, `v[0..M]` satisfying
//       `u[i] + v[j] <= a[i-1][j-1]`. Incrementally match worker `i = 1..N`
//       using a Dijkstra-like augmenting-path search from dummy column `0`
//       with slack array `dist[j]`. Updating potentials by `delta` preserves
//       dual feasibility and tightens the next column until a free column is
//       reached; augmenting flips `p[]` along `pre[]`. `-v[0]` equals the
//       exact minimum assignment cost.
// Traps: Requires rectangular `a` with `N <= M` (returns `{INF, {}}` if
//        `N > M` or ragged). Returns `{0, {}}` if `N == 0`. Keep `|a[i][j]|`
//        well below `INF / N` (e.g., `<= 1e12`) to prevent `ll` overflow.
// Complexity: Time O(N^2 * M); Space O(N + M) auxiliary.
pair<ll, vector<int>> hungarian(const vector<vector<ll>> &a) {
    if (a.empty()) return {0, {}};

    int rows = (int)a.size();
    int cols = (int)a[0].size();
    int n = rows + 1; // Workers + 1 (1-based internally)
    int m = cols + 1; // Jobs + 1 (0 is dummy job)

    vector<ll> u(n, 0), v(m, 0);
    vector<int> p(m, 0); // p[j] = worker assigned to job j
    vector<int> ans(rows, -1);

    for (int i = 1; i < n; i++) {
        p[0] = i;
        int j0 = 0;

        vector<ll> dist(m, INF);
        vector<int> pre(m, -1);
        vector<bool> done(m, false);

        // Dijkstra-like search for shortest augmenting path in residual duals
        do {
            done[j0] = true;
            int i0 = p[j0], j1 = 0;
            ll delta = INF;

            for (int j = 1; j < m; j++) {
                if (!done[j]) {
                    ll cur = a[i0 - 1][j - 1] - u[i0] - v[j];
                    if (pre[j] == -1 || cur < dist[j]) {
                        dist[j] = cur;
                        pre[j] = j0;
                    }
                    if (j1 == 0 || dist[j] < delta) {
                        delta = dist[j];
                        j1 = j;
                    }
                }
            }

            // Update dual potentials and remaining slacks
            for (int j = 0; j < m; j++) {
                if (done[j]) {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    dist[j] -= delta;
                }
            }
            j0 = j1;
        } while (p[j0] != 0);

        // Augment matching along the alternating path
        while (j0 != 0) {
            int j1 = pre[j0];
            p[j0] = p[j1];
            j0 = j1;
        }
    }

    for (int j = 1; j < m; j++) {
        if (p[j] != 0) {
            ans[p[j] - 1] = j - 1;
        }
    }

    return {-v[0], ans};
}

int main() {
    // 3 workers, 4 jobs (N <= M, includes negative cost)
    vector<vector<ll>> cost = {
        {9, 2, 7, 8},
        {6, 4, 3, 7},
        {5, 8, -1, 8}
    };

    auto [min_total_cost, assignment] = hungarian(cost);
    cout << "Minimum Cost: " << min_total_cost << "\n";
    for (int i = 0; i < (int)assignment.size(); i++) {
        cout << "Worker " << i << " -> Job " << assignment[i]
             << " (cost " << cost[i][assignment[i]] << ")\n";
    }
    return 0;
}
