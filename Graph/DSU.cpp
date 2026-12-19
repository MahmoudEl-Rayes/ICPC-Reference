// ============================================================================
// Disjoint Set Union (DSU / Union-Find)
// ============================================================================
// When to use:
//   - Dynamic undirected connectivity, component counts, component sizes,
//     Kruskal MST, offline queries with edge additions only.
//   - If you need dynamic bipartiteness / odd-cycle checks, use DSU_Bipartite.
//   - If you need undo / edge deletions / D&C on time, use DSU_Rollback.
//
// Complexities (N = number of nodes, alpha = inverse Ackermann <= 4):
//   - init:     O(N)
//   - getRoot:  O(alpha(N)) amortized
//   - Union:    O(alpha(N)) amortized
//   - sameSet:  O(alpha(N)) amortized
//   - compSize: O(alpha(N)) amortized
//   - Space:    O(N)
//
// Indexing & Traps:
//   - Supports BOTH 0-based [0..n-1] and 1-based [1..n] nodes; do NOT mix
//     node 0 and node n in the same n-vertex graph or comps_num will drift.
//   - Self-merge Union(u, u) returns false without altering comps_num.
// ============================================================================

// Problem: Maintain disjoint sets under union and connectivity/size queries.
// Idea: Path compression in getRoot() flattens find paths; union by size in
//       Union() attaches the smaller component root under the larger root.
// Traps: Always call init(n) to reset between testcases.
// Complexity: Time O(alpha(N)) amortized per operation, Space O(N).
struct DSU {
    vector<int> Root, comp_size;
    int comps_num;

    DSU(int n = 0) {
        init(n);
    }

    void init(int n) {
        comps_num = n;
        Root.resize(n + 1);
        comp_size.assign(n + 1, 1);
        iota(Root.begin(), Root.end(), 0);
    }

    int getRoot(int node) {
        if (node == Root[node]) return node;
        return Root[node] = getRoot(Root[node]); // Path Compression
    }

    // Union by Size; returns true if merged, false if already in same set
    bool Union(int u, int v) {
        u = getRoot(u);
        v = getRoot(v);
        if (u == v) return false;

        // Small-to-Large optimization (always attach smaller to larger)
        if (comp_size[u] > comp_size[v]) swap(u, v);

        Root[u] = v;
        comp_size[v] += comp_size[u];
        comps_num--;
        return true;
    }

    bool sameSet(int u, int v) {
        return getRoot(u) == getRoot(v);
    }

    int compSize(int node) {
        return comp_size[getRoot(node)];
    }
};

int main() {
    DSU dsu(5);
    dsu.Union(1, 2);
    dsu.Union(2, 3);
    dsu.Union(4, 5);

    cout << "sameSet(1, 3): " << dsu.sameSet(1, 3) << "\n";
    cout << "sameSet(1, 4): " << dsu.sameSet(1, 4) << "\n";
    cout << "compSize(1): " << dsu.compSize(1) << "\n";
    cout << "comps_num: " << dsu.comps_num << "\n";
    return 0;
}
