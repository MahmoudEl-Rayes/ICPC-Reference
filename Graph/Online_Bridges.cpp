// ============================================================================
// Online Bridges / Dynamic 2-Edge-Connected Components
// ============================================================================
// When to use:
//   - ONLINE queries: undirected edges are added one by one and you must know
//     the current number of bridges (or whether two vertices are in the same
//     2-edge-connected component) immediately after each addition.
//   - If ALL edges are known upfront (offline), use Bridges_Articulation.cpp
//     for strict O(V + E) time and a smaller constant factor.
//
// Complexities (N = vertices, M = edge additions):
//   - Constructor / init: O(N)
//   - Total over M calls: O(N log N + M log N) amortized (small-to-large)
//   - Space:              O(N)
//
// Indexing & Traps:
//   - STRICTLY 0-BASED indexing `[0 .. n - 1]`. For 1-based input, call
//     `add_edge(u - 1, v - 1)`.
//   - Maintains bridge COUNT (`bridges`) and 2ECC representatives (`find_2ecc`),
//     not an explicit list of bridge edge IDs.
//   - Self-loops `add_edge(u, u)` are no-ops; parallel edges merge the two
//     endpoints into the same 2ECC and decrement `bridges` by 1.
//   - Safe for `n == 0` and out-of-bounds vertex indices (ignored safely).
// ============================================================================

// Problem: Dynamically maintain 2-edge-connected components and the exact
//          bridge count under online undirected edge insertions.
// Idea: Maintain a forest of 2ECCs using two DSUs:
//       - `dsu_2ecc`: contracts cycles into single super-nodes.
//       - `dsu_cc`: tracks connected components for small-to-large re-rooting.
//       Adding an edge between different trees increments `bridges` and links
//       the smaller tree under the larger. Adding an edge inside the same tree
//       walks upward from both endpoints simultaneously to their LCA, contracts
//       both paths into the LCA, and decrements `bridges` for each contracted edge.
// Traps: `lca_iteration` avoids clearing `last_visit` in O(N) per merge; do
//        not exceed `2e9` merges (int overflow). Always pass 0-based indices.
// Complexity: Time O((N + M) log N) total, Space O(N).
struct OnlineBridges {
    int n;
    int bridges;
    int lca_iteration;

    vector<int> par;
    vector<int> dsu_2ecc;
    vector<int> dsu_cc;
    vector<int> dsu_cc_size;
    vector<int> last_visit;

    OnlineBridges(int _n = 0) { init(_n); }

    void init(int _n) {
        bridges = 0;
        lca_iteration = 0;
        n = _n;
        par.assign(n, -1);
        dsu_2ecc.resize(n);
        dsu_cc.resize(n);
        dsu_cc_size.assign(n, 1);
        last_visit.assign(n, 0);

        for (int i = 0; i < n; ++i) {
            dsu_2ecc[i] = i;
            dsu_cc[i] = i;
        }
    }

    int find_2ecc(int v) {
        if (v == -1) return -1;
        return dsu_2ecc[v] == v ? v : dsu_2ecc[v] = find_2ecc(dsu_2ecc[v]);
    }

    int find_cc(int v) {
        v = find_2ecc(v);
        return dsu_cc[v] == v ? v : dsu_cc[v] = find_cc(dsu_cc[v]);
    }

    // Re-root the bridge tree of v's connected component at v
    void make_root(int v) {
        int root = v;
        int child = -1;
        while (v != -1) {
            int p = find_2ecc(par[v]);
            par[v] = child;
            dsu_cc[v] = root;
            child = v;
            v = p;
        }
        // Transfer component size from the old root (`child`) to the new root
        dsu_cc_size[root] = dsu_cc_size[child];
    }

    // Contract the tree path between a and b into their LCA
    void merge_path(int a, int b) {
        ++lca_iteration;
        vector<int> path_a, path_b;
        int lca = -1;

        // Walk upward in lockstep from both endpoints to find the LCA in O(path_len)
        while (lca == -1) {
            if (a != -1) {
                a = find_2ecc(a);
                path_a.push_back(a);
                if (last_visit[a] == lca_iteration) {
                    lca = a;
                    break;
                }
                last_visit[a] = lca_iteration;
                a = par[a];
            }
            if (b != -1) {
                b = find_2ecc(b);
                path_b.push_back(b);
                if (last_visit[b] == lca_iteration) {
                    lca = b;
                    break;
                }
                last_visit[b] = lca_iteration;
                b = par[b];
            }
        }

        // Compress both branches into LCA and remove contracted bridges
        for (int v : path_a) {
            dsu_2ecc[v] = lca;
            if (v == lca) break;
            --bridges;
        }
        for (int v : path_b) {
            dsu_2ecc[v] = lca;
            if (v == lca) break;
            --bridges;
        }
    }

    // Add undirected edge (a, b) (0-based)
    void add_edge(int a, int b) {
        a = find_2ecc(a);
        b = find_2ecc(b);

        // Already in the same 2ECC (includes self-loops)
        if (a == b) return;

        int ca = find_cc(a);
        int cb = find_cc(b);

        if (ca != cb) {
            // Different connected components: new edge is a bridge
            ++bridges;

            // Small-to-large: re-root the smaller tree and attach it to the larger
            if (dsu_cc_size[ca] > dsu_cc_size[cb]) {
                swap(a, b);
                swap(ca, cb);
            }
            make_root(a);
            par[a] = dsu_cc[a] = b;
            dsu_cc_size[cb] += dsu_cc_size[a];
        } else {
            // Same connected component: closes a cycle and removes bridges on the path
            merge_path(a, b);
        }
    }
};

int main() {
    // 4 vertices (0-based): add 0-1 (1), 1-2 (2), 2-0 (0), 2-3 (1), 2-3 parallel (0)
    OnlineBridges ob(4);
    vector<pair<int, int>> edges = {{0, 1}, {1, 2}, {2, 0}, {2, 3}, {2, 3}};

    for (auto &e : edges) {
        ob.add_edge(e.first, e.second);
        cout << "After (" << e.first << "," << e.second << ") -> bridges = "
             << ob.bridges << "\n";
    }
    return 0;
}
