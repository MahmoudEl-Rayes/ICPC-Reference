// ============================================================================
// Tree Knapsack DP (O(N * K) Subtree-Size Bounded Merging)
// ============================================================================
// When to use:
//   - Knapsack-style DP on trees where each node picks a count/weight up to K
//     from its subtree (e.g., min-cost walk visiting K nodes, selecting K
//     connected nodes of max value).
//   - Typical constraints: N * K <= 1e8 (e.g., N, K <= 10000).
//   - Naive loops 1..K x 1..K take O(N * K^2); bounding by current subtree
//     sizes `min(sz[node], k)` and `min(sz[ch], k)` reduces total work to
//     strictly O(N * K) across the entire tree.
//
// Complexities (N = vertices, K = capacity):
//   - clear(n, k):     O(N)
//   - DFS / solve:     O(N * K) time
//   - Space:           O(N * K) worst-case (trimmed via dynamic resize +
//                      immediate child deallocation `shrink_to_fit`)
//
// Indexing & Traps:
//   - 1-BASED vertices `[1..n]`. `k > n` returns `OO`; `k == 0` returns `0`.
//   - O(N * K) PROOF: Both loops MUST be bounded by `min(sz[node], k)` and
//     `min(sz[ch], k - sz_node)` BEFORE adding `sz[ch]` to `sz[node]`.
//   - BACKWARD LOOP: `sz_node` iterates downwards so `dp[node][sz_node + sz_ch]`
//     never overwrites an unread state (valid because `sz_ch >= 1`). If your
//     problem allows `sz_ch == 0`, copy into a temporary `ndp` array instead!
//   - SAFE INF: `OO = 1e18` ensures `2*w + OO + OO` never overflows `ll`.
//   - MEMORY: Immediately `dp[ch].clear(); dp[ch].shrink_to_fit();` after
//     merging each child to prevent MLE when N, K = 10000.
// ============================================================================

const int N = 10005;     // UPDATE: max number of vertices + 5
const ll OO = (ll)1e18;  // UPDATE: infinity sentinel (> max possible cost, 2*OO < LLONG_MAX)

vector<vector<pair<int, ll>>> adj;
int n, k;
int sz[N];
// UPDATE: State `dp[node][cnt][0/1]`
// Current logic (min-cost walk starting at `node` visiting `cnt` subtree nodes):
//   0 = walk must return to `node` (every chosen edge traversed twice)
//   1 = walk may end anywhere inside the visited set (one path traversed once)
vector<array<ll, 2>> dp[N];

// Problem: Reset global adjacency list, sizes, and DP tables between test cases.
// Idea: Store `_n` and `_k`, resize `adj`, and release all child DP vectors.
// Traps: Call before each test case.
// Complexity: Time O(N), Space O(N).
void clear(int _n, int _k) {
    n = _n;
    k = _k;
    adj.assign(n + 1, {});
    for (int i = 1; i <= n; ++i) {
        sz[i] = 0;
        dp[i].clear();
        dp[i].shrink_to_fit();
    }
}

// Problem: Compute minimum walk cost to visit `cnt` (1 <= cnt <= min(sz[node], k))
//          nodes in `node`'s subtree starting at `node`, either returning to
//          `node` (`[0]`) or ending at any visited node (`[1]`).
// Idea: Merge each child `ch` (edge weight `w`) into `node` using subtree-size
//       bounded loops `sz_node in [min(sz[node], k) .. 1]` and
//       `sz_ch in [min(sz[ch], k - sz_node) .. 1]`. Update `sz[node]` AFTER
//       merging and immediately free `dp[ch]` to keep memory low.
// Traps: Requires `k >= 1` and `w >= 0`.
// Complexity: Time O(N * K), Space O(N * K) worst-case.
void DFS(int node = 1, int par = 0) {
    // 1. Initialize base case (picking `node` itself: size 1, cost 0)
    sz[node] = 1;
    dp[node].assign(2, {OO, OO});
    dp[node][1][0] = 0; // Start and end at `node`
    dp[node][1][1] = 0; // Start at `node`, end anywhere in visited set

    for (auto &edge : adj[node]) {
        int ch = edge.first;
        ll w = edge.second;
        if (ch == par) continue;

        DFS(ch, node);

        int cur_lim = min(sz[node], k);
        int ch_lim = min(sz[ch], k);
        int new_lim = min(sz[node] + sz[ch], k);
        dp[node].resize(new_lim + 1, {OO, OO});

        // 2. O(N * K) subtree-size bounded knapsack merge
        for (int sz_node = cur_lim; sz_node >= 1; --sz_node) {
            int max_ch = min(ch_lim, k - sz_node);
            for (int sz_ch = max_ch; sz_ch >= 1; --sz_ch) {
                int tot = sz_node + sz_ch;
                // UPDATE: Merge logic for your problem
                dp[node][tot][0] = min(dp[node][tot][0], 2LL * w + dp[ch][sz_ch][0] + dp[node][sz_node][0]);
                dp[node][tot][1] = min(dp[node][tot][1], 2LL * w + dp[ch][sz_ch][0] + dp[node][sz_node][1]);
                dp[node][tot][1] = min(dp[node][tot][1], w + dp[ch][sz_ch][1] + dp[node][sz_node][0]);
            }
        }

        // 3. Free child DP immediately to prevent MLE
        dp[ch].clear();
        dp[ch].shrink_to_fit();
        sz[node] += sz[ch];
    }
}

// Problem: Return the minimum walk cost starting at `root` to visit `k` nodes
//          (ending anywhere, `dp[root][k][1]`; use `[0]` if returning to root).
// Idea: Handle `k == 0` and `k > n`, run DFS, and verify component size >= `k`.
// Traps: Returns `0` when `k == 0`, `OO` when `k > n` or component size < `k`.
// Complexity: Time O(N * K), Space O(N * K).
ll solve_knapsack(int root = 1) {
    if (k == 0) return 0;
    if (k > n) return OO;
    DFS(root, 0);
    if (sz[root] < k) return OO;
    return dp[root][k][1]; // Use dp[root][k][0] if walk must return to root
}

int main() {
    // Weighted tree (n = 5, k = 3):
    // 1-2 (w=2), 1-3 (w=5), 2-4 (w=1), 2-5 (w=4)
    clear(5, 3);
    vector<tuple<int, int, ll>> edges = {
        {1, 2, 2}, {1, 3, 5}, {2, 4, 1}, {2, 5, 4}
    };
    for (auto &e : edges) {
        int u = get<0>(e), v = get<1>(e);
        ll w = get<2>(e);
        adj[u].push_back({v, w});
        adj[v].push_back({u, w});
    }

    ll best_walk = solve_knapsack(1);
    ll best_tour = (k <= sz[1] ? dp[1][k][0] : OO);
    cout << "Min walk visiting 3 nodes from root 1: " << best_walk << "\n";
    cout << "Min tour returning to root 1:          " << best_tour << "\n";
    return 0;
}
