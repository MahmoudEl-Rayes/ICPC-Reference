// ============================================================================
// Bipartite DSU (Disjoint Set Union with Parity)
// ============================================================================
// When to use:
//   - Dynamically add undirected edges while checking whether each connected
//     component remains bipartite (2-colorable / free of odd cycles).
//   - Also supports 2-coloring parity queries via findSet(u).second.
//   - If you also need edge deletions / rollback / sliding windows, use
//     DSU_Rollback.cpp instead.
//
// Complexities (N = number of nodes, alpha = inverse Ackermann <= 4):
//   - init:        O(N)
//   - findSet:     O(alpha(N)) amortized
//   - addEdge:     O(alpha(N)) amortized
//   - isBipartite: O(alpha(N)) amortized
//   - compSize:    O(alpha(N)) amortized
//   - Space:       O(N)
//
// Indexing & Traps:
//   - Supports BOTH 0-based [0..n-1] and 1-based [1..n] nodes.
//   - Self-loop addEdge(u, u) forms an odd cycle of length 1 -> marks the
//     component non-bipartite and returns false.
//   - Once a component becomes non-bipartite, it stays non-bipartite even if
//     subsequent edges match colors or merge with bipartite components.
// ============================================================================

// Problem: Maintain connected components and per-component bipartiteness under
//          online edge additions (enforcing opposite colors on endpoints).
// Idea: Store par[u] = {parent, parity_to_parent}. Path compression XOR-accumulates
//       parity to the root. Merging rootV under rootU uses weight
//       `colorU ^ colorV ^ 1` so u and v get opposite colors.
// Traps: `addEdge` returns whether the merged component is STILL bipartite (not
//        whether two components merged).
// Complexity: Time O(alpha(N)) amortized per operation, Space O(N).
struct DSU_Bipartite {
    vector<pair<int, int>> par; // {parent, parity_relative_to_parent}
    vector<int> sz;
    vector<int> bipartite;      // 1 if component is bipartite, 0 if it has an odd cycle

    DSU_Bipartite(int n = 0) {
        init(n);
    }

    void init(int n) {
        par.resize(n + 1);
        sz.assign(n + 1, 1);
        bipartite.assign(n + 1, 1);
        for (int i = 0; i <= n; i++) {
            par[i] = {i, 0};
        }
    }

    pair<int, int> findSet(int u) {
        if (u != par[u].first) {
            int parity = par[u].second;
            par[u] = findSet(par[u].first);
            par[u].second ^= parity; // Accumulate parity along the compressed path
        }
        return par[u];
    }

    // Adds undirected edge (u, v) enforcing different colors.
    // Returns true if the component remains bipartite, false on odd cycle.
    bool addEdge(int u, int v) {
        pair<int, int> pU = findSet(u);
        pair<int, int> pV = findSet(v);

        int rootU = pU.first, colorU = pU.second;
        int rootV = pV.first, colorV = pV.second;

        if (rootU == rootV) {
            // Already in the same component: check for odd cycle (same color)
            if (colorU == colorV) {
                bipartite[rootU] = 0;
                return false;
            }
        } else {
            // Different components: merge smaller into larger (Union by Size)
            if (sz[rootU] < sz[rootV]) {
                swap(rootU, rootV);
                swap(colorU, colorV);
            }
            // colorU ^ colorV ^ 1 ensures u and v get opposite colors
            par[rootV] = {rootU, colorU ^ colorV ^ 1};
            bipartite[rootU] &= bipartite[rootV];
            sz[rootU] += sz[rootV];
        }
        return bipartite[rootU] != 0;
    }

    bool isBipartite(int u) {
        return bipartite[findSet(u).first] != 0;
    }

    int compSize(int u) {
        return sz[findSet(u).first];
    }
};

int main() {
    DSU_Bipartite dsu(4);
    cout << "add (1,2): " << dsu.addEdge(1, 2) << "\n";
    cout << "add (2,3): " << dsu.addEdge(2, 3) << "\n";
    cout << "add (3,4): " << dsu.addEdge(3, 4) << "\n";
    cout << "add (4,1) [even cycle]: " << dsu.addEdge(4, 1) << "\n";
    cout << "add (1,3) [odd cycle]: " << dsu.addEdge(1, 3) << "\n";
    cout << "isBipartite(1): " << dsu.isBipartite(1) << ", compSize(1): " << dsu.compSize(1) << "\n";
    return 0;
}
