// ============================================================================
// Game Theory: Green Hackenbush on Trees (Colon Principle)
// ============================================================================
// When to use:
//   - Two players alternate cutting any edge of a rooted tree (ground = root).
//     Any component disconnected from the ground falls away immediately.
//     Last player to move wins (impartial normal-play game).
//   - For general graphs with cycles / multi-edges / self-loops, use
//     `Game_Theory_Green_Hackenbush_Graph.cpp` instead.
//
// Theory (Colon Principle):
//   - Attaching a subtree `T` to a vertex via a single edge produces a branch
//     with `SG = SG(T) + 1`.
//   - Branches meeting at `u` are independent subgames, so:
//       `SG(u) = XOR_{ch in children(u)} (1 + SG(ch))`
//   - First player wins iff `SG(root) != 0`.
//
// Complexities (N = vertices):
//   - DFS:   O(N)
//   - Space: O(N)
//
// Indexing & Traps:
//   - 1-BASED vertex indexing `[1..n]`, default ground root is `1`.
//   - Empty tree (`n == 0`) or single ground node (`n == 1`) has `SG = 0`
//     (Second player wins).
//   - Disconnected forest with multiple trees touching ground: XOR `DFS(r, -1)`
//     across every ground vertex `r` (components not touching ground fall off
//     and contribute 0).
//   - Reset `adj.assign(n + 1, vector<int>())` between test cases and guard
//     `n <= 0 || n >= MAXN`.
// ============================================================================

const int MAXN = 200005; // UPDATE: max number of vertices + 5
vector<vector<int>> adj;

// Problem: Compute the Sprague-Grundy number of the Green Hackenbush tree
//          rooted at `node`.
// Idea: Apply the Colon Principle bottom-up: each child edge adds 1 to the
//       child's SG value, and sibling branches combine via XOR.
// Traps: Input graph must be a tree (no cycles).
// Complexity: Time O(N), Space O(N) recursion stack.
int DFS(int node = 1, int par = -1) {
    int ret = 0;
    for (int ch : adj[node]) {
        if (ch != par) {
            ret ^= (1 + DFS(ch, node));
        }
    }
    return ret;
}

int main() {
    // Example tree rooted at 1: edges (1-2), (1-3), (2-4)
    // Branch 1-2-4 has SG = 2; branch 1-3 has SG = 1 -> total SG = 2 ^ 1 = 3.
    int n = 4;
    adj.assign(n + 1, vector<int>());
    vector<pair<int, int>> edges = {{1, 2}, {1, 3}, {2, 4}};
    for (auto &e : edges) {
        adj[e.first].push_back(e.second);
        adj[e.second].push_back(e.first);
    }

    int sg = DFS(1, -1);
    cout << "Tree SG = " << sg << " -> "
         << (sg != 0 ? "First" : "Second") << "\n";
    return 0;
}
