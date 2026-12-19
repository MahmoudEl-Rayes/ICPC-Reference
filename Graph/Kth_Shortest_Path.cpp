// ============================================================================
// K-th Shortest Path (Modified Dijkstra - Allows Revisiting Nodes/Edges)
// ============================================================================
// When to use:
//   - Find the K-th shortest walk (not necessarily simple; revisiting vertices
//     and looping around cycles is allowed) from `startNode` to `endNode` in a
//     graph with NON-NEGATIVE edge weights (w >= 0).
//   - Practical when K * E <= 2e6 (e.g., CSES Flight Routes: N=1e5, M=2e5, K=10).
//   - If STRICTLY distinct path lengths are required (e.g., strictly 2nd
//     shortest path), ignore popped states whose cost equals the last recorded
//     cost at `curr.to`.
//
// Complexities (V = vertices, E = edges):
//   - getKthShortestPath: O(K * E log(K * V))
//   - Space:              O(V + K * E)
//
// Indexing & Traps:
//   - Supports BOTH 0-based `adj(n)` and 1-based `adj(n + 1)` seamlessly.
//   - REQUIRES all edge weights `cost >= 0` (negative weights break Dijkstra).
//   - When `startNode == endNode`, the 1st shortest path is the 0-edge walk of
//     cost 0 (ask for `K + 1` if a non-empty walk is required).
//   - Returns `-1` if fewer than `K` paths exist (disconnected or finite DAG).
// ============================================================================

struct edge {
    int to;
    ll cost;

    // Reverse comparison so `priority_queue<edge>` pops the minimum cost first
    bool operator<(const edge &e) const {
        return cost > e.cost;
    }
};

// Problem: Compute the cost of the K-th shortest path (walk) from `startNode`
//          to `endNode` in a non-negative weighted graph.
// Idea: Run Dijkstra allowing each node to be popped up to K times (tracked by
//       `cnt[u]`). Because all weights are >= 0, the K-th time `endNode` is
//       popped from the min-heap gives the exact K-th shortest path cost.
// Traps: Requires non-negative edge weights. Skipping pushes when
//        `cnt[neighbor.to] >= K` prunes stale PQ entries.
// Complexity: Time O(K * E log(K * V)), Space O(V + K * E).
ll getKthShortestPath(int startNode, int endNode, int K, int n,
                      const vector<vector<edge>> &adj) {
    priority_queue<edge> pq;
    pq.push({startNode, 0});

    vector<int> cnt(n + 1, 0);

    while (!pq.empty()) {
        edge curr = pq.top();
        pq.pop();

        if (cnt[curr.to] >= K) continue;
        cnt[curr.to]++;

        // K-th pop of endNode is guaranteed to be the K-th shortest walk
        if (curr.to == endNode && cnt[curr.to] == K) {
            return curr.cost;
        }

        for (const auto &neighbor : adj[curr.to]) {
            if (cnt[neighbor.to] >= K) continue;
            pq.push({neighbor.to, curr.cost + neighbor.cost});
        }
    }

    return -1; // Fewer than K paths exist (disconnected or finite DAG)
}

int main() {
    int n = 4;
    vector<vector<edge>> adj(n + 1);
    adj[1].push_back({2, 1});
    adj[1].push_back({3, 3});
    adj[2].push_back({4, 4});
    adj[3].push_back({4, 2});
    adj[2].push_back({3, 1});

    // Paths 1 -> 4: (1-2-3-4)=4, (1-2-4)=5, (1-3-4)=5
    for (int k = 1; k <= 4; k++) {
        cout << k << "-th shortest path (1 -> 4): "
             << getKthShortestPath(1, 4, k, n, adj) << "\n";
    }
    return 0;
}
