// Anti-Collision Tree Hashing (Subtree and Isomorphism)
// Computes a canonical 64-bit integer hash for a tree or its subtrees using
// SplitMix64 combined with a randomized runtime salt.
//
// Notes:
// - Tree Isomorphism compares structure only (node IDs do not matter).
// - Subtree equality in O(1): after build_rooted(...), check sub_hash[u] == sub_hash[v].
// - ORDERED: left-to-right child order matters (hash = hash * base + shift_mix(child_hash)).
// - UNORDERED: child order does not matter (hash += shift_mix(child_hash)).
// - ROOTED: call build_rooted(root).
// - UNROOTED: call get_unrooted_hash() to root at the tree centroid(s).
//
// Warnings:
// 1. Node Indexing: 0-based indexing (0 to N - 1).
// 2. Multiple Trees: Instantiate both trees in the same run so they share tree_hash_salt.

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
            tree_base_val = rng_tree(); // Secure base value for leaves (prevents 1-based hacking)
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

    // DFS for UNORDERED TREES (Order of children does NOT matter)
    void dfs_rooted_unordered(int u, int p) {
        sub_hash[u] = tree_base_val;
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_unordered(v, u);
                // Commutative sum makes a + b = b + a (Swapping branches gives same hash)
                sub_hash[u] += shift_mix(sub_hash[v]);
            }
        }
    }

    // DFS for ORDERED TREES (Left-to-Right order DOES matter)
    void dfs_rooted_ordered(int u, int p) {
        sub_hash[u] = tree_base_val;
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_ordered(v, u);
                // Polynomial rolling: Order strictly changes the final hash
                sub_hash[u] = sub_hash[u] * tree_ordered_base + shift_mix(sub_hash[v]);
            }
        }
    }

    // Builds hashes for all subtrees assuming the tree is explicitly rooted at root.
    // is_ordered: true if left-to-right matters, false if branches can be swapped.
    void build_rooted(int root, bool is_ordered = false) {
        if (is_ordered) {
            dfs_rooted_ordered(root, -1);
        } else {
            dfs_rooted_unordered(root, -1);
        }
    }

    // DFS to find subtree sizes and identify Tree Centers (For UNROOTED trees)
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

    // Computes the canonical hash of an UNROOTED tree.
    // It automatically finds the center(s), roots the tree there, and returns a unique Hash.
    // Call this for Tree Isomorphism checks when no root is specified.
    uint64_t get_unrooted_hash(bool is_ordered = false) {
        if (n == 0) return 0;

        centroids.clear();
        get_centroids(0, -1); // Arbitrary start node to find centroids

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

// Variant 2: Anti-Collision Tree Hashing (Labeled & Unlabeled)
// Set node labels/values in val[] before hashing:
//   TreeHasher hasher(n);
//   hasher.val[0] = 'M'; hasher.val[1] = 'F';
// Leave val[] as 0 for standard unlabeled tree hashing.

#include <bits/stdc++.h>
using namespace std;

// Global random salts
mt19937_64 rng_tree(chrono::steady_clock::now().time_since_epoch().count());
uint64_t tree_hash_salt = 0;
uint64_t tree_base_val = 0;
uint64_t tree_ordered_base = 0;
bool is_tree_hash_init = false;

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
    vector<uint64_t> val; // Node labels/values (e.g., 'M', 'F')
    vector<int> sz;
    vector<int> centroids;

    TreeHasher(int n) : n(n) {
        if (!is_tree_hash_init) {
            tree_hash_salt = rng_tree();
            tree_base_val = rng_tree();
            tree_ordered_base = rng_tree() | 1;
            is_tree_hash_init = true;
        }
        adj.resize(n);
        sub_hash.resize(n, 0);
        val.resize(n, 0); // Default to 0 (Unlabeled)
        sz.resize(n, 0);
    }

    void add_edge(int u, int v) {
        adj[u].push_back(v);
        adj[v].push_back(u);
    }

    // For Directed graphs (like the DAG problem after reversing)
    void add_directed_edge(int u, int v) {
        adj[u].push_back(v);
    }

    // Helper: Securely hashes the node's value
    uint64_t get_node_base(int u) {
        // Mix the node's specific value with the global base
        return shift_mix(val[u] ^ tree_base_val);
    }

    // DFS for UNORDERED TREES (Order of children does NOT matter)
    void dfs_rooted_unordered(int u, int p) {
        sub_hash[u] = get_node_base(u); // Base depends on node label
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_unordered(v, u);
                sub_hash[u] += shift_mix(sub_hash[v]);
            }
        }
    }

    // DFS for ORDERED TREES (Left-to-Right order DOES matter)
    void dfs_rooted_ordered(int u, int p) {
        sub_hash[u] = get_node_base(u); // Base depends on node label
        for (int v : adj[u]) {
            if (v != p) {
                dfs_rooted_ordered(v, u);
                sub_hash[u] = sub_hash[u] * tree_ordered_base + shift_mix(sub_hash[v]);
            }
        }
    }

    void build_rooted(int root, bool is_ordered = false) {
        if (is_ordered) dfs_rooted_ordered(root, -1);
        else dfs_rooted_unordered(root, -1);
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
        if (n == 0) return 0;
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
