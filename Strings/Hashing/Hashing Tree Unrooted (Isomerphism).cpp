// Anti-Collision Tree Hashing (Subtree and Isomorphism)
// Computes a canonical 64-bit integer hash for a tree or its subtrees.
// Uses a non-linear deterministic mixing function (SplitMix64) combined
// with a randomized runtime salt.
//
// Ordered vs Unordered:
// - UNORDERED (Default): Uses += for commutative hashing. Order of children
//   does not matter. O(N) time.
// - ORDERED: Uses polynomial rolling hash = hash * base + child_hash. Order of
//   children matters (left-to-right).
//
// Warnings:
// 1. Node Indexing: 0-based indexing (0 to N - 1).
// 2. Cross-Run Inconsistency: Do not precompute hashes offline.
// 3. Comparing Multiple Trees: Instantiate both in the same run so they share
//    the global tree_hash_salt.
//
// Usage:
// TreeHasher treeA(n);
// treeA.add_edge(0, 1); treeA.add_edge(0, 2);
// uint64_t canonical_hash = treeA.get_unrooted_hash();

#include <bits/stdc++.h>
using namespace std;

// Global random salts to ensure safety across the entire execution
mt19937_64 rng_tree(chrono::steady_clock::now().time_since_epoch().count());
uint64_t tree_hash_salt = 0;
uint64_t tree_base_val = 0;
uint64_t tree_ordered_base = 0;
bool is_tree_hash_init = false;

// Robust 64-bit non-linear mixing function (Splitmix64 variant)
uint64_t shift_mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15 + tree_hash_salt;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
    x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
    return x ^ (x >> 31);
}

struct TreeHasher {
    int n;
    vector<vector<int>> adj;
    vector<uint64_t> sub_hash;
    vector<int> sz;
    vector<int> centroids;

    // Initializes the tree with 'N' nodes (0-indexed)
    TreeHasher(int n) : n(n) {
        if (!is_tree_hash_init) {
            tree_hash_salt = rng_tree();
            tree_base_val = rng_tree(); // Secure base value for leaves
            tree_ordered_base = rng_tree() | 1; // Odd base for ordered polynomial rolling
            is_tree_hash_init = true;
        }
        adj.resize(n);
        sub_hash.resize(n, 0);
        sz.resize(n, 0);
    }

    // Add an undirected edge between u and v (0-indexed)
    void add_edge(int u, int v) {
        adj[u].push_back(v);
        adj[v].push_back(u);
    }

    // DFS to compute the subtree hashes for a specific root (UNORDERED TREES)
    void dfs_rooted_unordered(int u, int p) {
        sub_hash[u] = tree_base_val; // Secure base instead of just 1
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_unordered(v, u);
                // Commutative sum makes a + b = b + a (Order doesn't matter)
                sub_hash[u] += shift_mix(sub_hash[v]);
            }
        }
    }

    // DFS to compute the subtree hashes for a specific root (ORDERED TREES)
    void dfs_rooted_ordered(int u, int p) {
        sub_hash[u] = tree_base_val;
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_ordered(v, u);
                // Polynomial rolling makes order matter: Hash = Hash * base + mix(child)
                sub_hash[u] = sub_hash[u] * tree_ordered_base + shift_mix(sub_hash[v]);
            }
        }
    }

    // Builds hashes for all subtrees assuming the tree is rooted at 'root'
    void build_rooted(int root, bool is_ordered = false) {
        if (is_ordered) {
            dfs_rooted_ordered(root, -1);
        } else {
            dfs_rooted_unordered(root, -1);
        }
    }

    // DFS to find subtree sizes and identify centroids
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

    // Computes the canonical hash of the entire tree regardless of how it was originally rooted.
    // Call this for Tree Isomorphism checks.
    uint64_t get_unrooted_hash(bool is_ordered = false) {
        if (n == 0) return 0;

        centroids.clear();
        get_centroids(0, -1);

        // A tree can have at most 2 centroids
        if (centroids.size() == 1) {
            build_rooted(centroids[0], is_ordered);
            return sub_hash[centroids[0]];
        } else {
            // If there are 2 centroids, we root at both, compute hashes,
            // and return the minimum to ensure canonical uniqueness.
            build_rooted(centroids[0], is_ordered);
            uint64_t h1 = sub_hash[centroids[0]];

            build_rooted(centroids[1], is_ordered);
            uint64_t h2 = sub_hash[centroids[1]];

            return min(h1, h2);
        }
    }
};
