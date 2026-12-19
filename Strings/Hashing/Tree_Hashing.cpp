// ============================================================================
// Anti-Collision Tree Hashing (Rooted Subtrees & Unrooted Isomorphism)
// ============================================================================
// When to use:
//   - Check rooted or unrooted tree isomorphism in O(N), or count distinct
//     subtree shapes. Uses randomized SplitMix64 mixing (hack-resistant).
//   - UNORDERED (default): child order ignored (`+=`); ORDERED (`is_ordered=true`):
//     child order matters (polynomial rolling).
//
// Complexities (N = vertices):
//   - build_rooted / get_unrooted_hash: O(N)
//   - Space:                            O(N) + O(N) DFS recursion stack
//
// Indexing & Traps:
//   - 0-based vertex indexing [0 .. n - 1].
//   - `get_unrooted_hash()` requires a single connected tree on all `n` nodes.
//   - Salts are randomized per run: compare trees within the same execution.
//   - Note: `uint64_t` is required here for SplitMix64 unsigned wrap-around.
// ============================================================================

mt19937_64 rng_tree(chrono::steady_clock::now().time_since_epoch().count());
uint64_t tree_hash_salt = 0;
uint64_t tree_base_val = 0;
uint64_t tree_ordered_base = 0;
bool is_tree_hash_init = false;

uint64_t shift_mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL + tree_hash_salt;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct TreeHasher {
    int n;
    vector<vector<int>> adj;
    vector<uint64_t> sub_hash;
    vector<int> sz;
    vector<int> centroids;

    TreeHasher(int n) : n(n) {
        if (!is_tree_hash_init) {
            tree_hash_salt = rng_tree();
            tree_base_val = rng_tree();
            tree_ordered_base = rng_tree() | 1ULL;
            is_tree_hash_init = true;
        }
        adj.resize(n);
        sub_hash.resize(n, 0);
        sz.resize(n, 0);
    }

    void add_edge(int u, int v) {
        adj[u].push_back(v);
        adj[v].push_back(u);
    }

    void dfs_rooted_unordered(int u, int p) {
        sub_hash[u] = tree_base_val; // UPDATE: mix node color here for labeled trees
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_unordered(v, u);
                sub_hash[u] += shift_mix(sub_hash[v]);
            }
        }
    }

    void dfs_rooted_ordered(int u, int p) {
        sub_hash[u] = tree_base_val; // UPDATE: mix node color here for labeled trees
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_ordered(v, u);
                sub_hash[u] = sub_hash[u] * tree_ordered_base + shift_mix(sub_hash[v]);
            }
        }
    }

    void build_rooted(int root, bool is_ordered = false) {
        if (is_ordered) {
            dfs_rooted_ordered(root, -1);
        } else {
            dfs_rooted_unordered(root, -1);
        }
    }

    void get_centroids(int u, int p) {
        sz[u] = 1;
        bool is_centroid = true;
        for (int v : adj[u]) {
            if (v != p) {
                get_centroids(v, u);
                sz[u] += sz[v];
                if (sz[v] > n / 2) is_centroid = false;
            }
        }
        if (n - sz[u] > n / 2) is_centroid = false;
        if (is_centroid) centroids.push_back(u);
    }

    uint64_t get_unrooted_hash(bool is_ordered = false) {
        centroids.clear();
        get_centroids(0, -1);

        if (centroids.size() == 1) {
            build_rooted(centroids[0], is_ordered);
            return sub_hash[centroids[0]];
        } else {
            build_rooted(centroids[0], is_ordered);
            uint64_t h1 = sub_hash[centroids[0]];

            build_rooted(centroids[1], is_ordered);
            uint64_t h2 = sub_hash[centroids[1]];

            return min(h1, h2);
        }
    }
};

int main() {
    TreeHasher treeA(3), treeB(3);
    treeA.add_edge(0, 1); treeA.add_edge(0, 2);
    treeB.add_edge(2, 0); treeB.add_edge(2, 1);
    if (treeA.get_unrooted_hash() == treeB.get_unrooted_hash()) {
        cout << "Isomorphic!\n";
    }
    return 0;
}
