// ============================================================================
// Advanced Binary Trie Toolkit (XOR < K, K-th XOR, XOR MEX & Tree Trie Merge)
// ============================================================================
// When to use:
//   - Count pairs/elements with `(y ^ x) < k`: `BinaryTrie::count_less_than`.
//   - 1-based K-th smallest value of `(y ^ x)`: `BinaryTrie::get_kth_min`.
//   - Minimum Excluded Value (MEX) of `{y ^ x}` (Sprague-Grundy / Nim):
//     `BinaryTrie::get_mex` (unique elements only).
//   - Subtree XOR-MEX queries on a tree (DSU on Binary Tries):
//     `BinaryTrieMerge` (`insert`, `merge_tries`, `get_mex`).
//
// Complexities (B = MAX_BIT + 1, N = total insertions):
//   - count_less_than / get_kth_min / get_mex: O(B)
//   - BinaryTrieMerge::merge_tries:            O(N * B) total across whole tree
//   - Space:                                   O(N * B) (~12 bytes/node;
//                                              lower MAX_BIT = 19 for <= 5e5
//                                              to save ~3x time and memory)
//
// Indexing & Traps:
//   - Valid values satisfy `0 <= x < (1LL << (MAX_BIT + 1))` (`MAX_BIT <= 62`).
//   - `BinaryTrie` (Section 1) uses root 0 for single-trie queries.
//   - `BinaryTrieMerge` (Section 2) reserves node 0 as the immutable NULL
//     sentinel; every non-empty root is >= 1 and `merge_tries` is
//     non-destructive (deduplicating leaves so all subtree roots remain valid).
//   - `BinaryTrie::get_mex` STRICTLY requires unique elements (check
//     `if (!trie.count(v)) trie.insert(v);` before inserting).
// ============================================================================

// ----------------------------------------------------------------------------
// 1. Single-Root Advanced BinaryTrie
// ----------------------------------------------------------------------------
// Problem: Dynamic 60-bit Binary Trie supporting XOR-less-than counting,
//          K-th minimum XOR order statistics, and global-XOR MEX queries.
// Idea: Maintain subtree counts `cnt` from MSB (`MAX_BIT`) down to LSB (`0`),
//       enabling O(MAX_BIT) order-statistic and full-subtree MEX walks.
// Traps: Assumes `0 <= x < (1LL << (MAX_BIT + 1))`. `get_mex` strictly
//        requires unique elements in the Trie (no duplicates).
// Complexity: O(MAX_BIT) per operation, Space O(N * MAX_BIT).
struct BinaryTrie {
    static const int MAX_BIT = 60; // UPDATE: 60 for <= 2e18, 30 for <= 2e9, 19 for <= 1e6

    struct Node {
        int next[2];
        int cnt = 0;

        Node() { memset(next, 0, sizeof next); }
    };

    vector<Node> t;

    BinaryTrie() { t.emplace_back(); }

    void insert(ll x) {
        int cur = 0;
        t[cur].cnt++;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            if (!t[cur].next[me]) {
                int nxt = (int)t.size();
                t[cur].next[me] = nxt;
                t.emplace_back();
            }
            cur = t[cur].next[me];
            t[cur].cnt++;
        }
    }

    int count(ll x) const {
        int cur = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            int nxt = t[cur].next[me];
            if (!nxt || t[nxt].cnt == 0) return 0;
            cur = nxt;
        }
        return t[cur].cnt;
    }

    void erase(ll x) {
        if (count(x) == 0) return;
        int cur = 0;
        t[cur].cnt--;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            cur = t[cur].next[me];
            t[cur].cnt--;
        }
    }

    void clear() {
        t.assign(1, Node());
    }

    // Problem: Count elements `y` currently in the Trie such that `(x ^ y) < k`.
    // Idea: Walk MSB to LSB comparing `(x ^ y)` with `k`. If bit `k_bit == 1`,
    //       taking the 0-XOR branch guarantees `(x ^ y) < k`, so add its entire
    //       `cnt` and continue down the 1-XOR branch. If `k_bit == 0`, we must
    //       follow the 0-XOR branch.
    // Traps: Returns 0 if `k <= 0` or Trie is empty. If `k >= (1LL << (MAX_BIT + 1))`,
    //        every valid XOR is < k -> `t[0].cnt`.
    // Complexity: Time O(MAX_BIT), Space O(1) auxiliary.
    int count_less_than(ll x, ll k) const {
        if (k <= 0 || t[0].cnt == 0) return 0;
        if (MAX_BIT < 62 && k >= (1LL << (MAX_BIT + 1))) return t[0].cnt;

        int cur = 0, ret = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me_x = (int)((x >> bit) & 1LL);
            int me_k = (int)((k >> bit) & 1LL);

            if (me_k == 1) {
                int same_path = t[cur].next[me_x];
                if (same_path) ret += t[same_path].cnt;
                cur = t[cur].next[me_x ^ 1];
            } else {
                cur = t[cur].next[me_x];
            }
            if (!cur || t[cur].cnt == 0) break;
        }
        return ret;
    }

    // Problem: Return the 1-based K-th smallest value among `{x ^ y}` for all
    //          elements `y` currently in the Trie (respecting multiplicities).
    // Idea: Order-statistic walk. At each bit, let `left_cnt` be the size of
    //       the 0-XOR branch (`next[me]`). If `k <= left_cnt`, descend there;
    //       otherwise subtract `left_cnt`, set `(1LL << bit)` in `ret`, and
    //       descend into the 1-XOR branch (`next[me ^ 1]`).
    // Traps: Returns -1 if `k <= 0` or `k > t[0].cnt`.
    // Complexity: Time O(MAX_BIT), Space O(1) auxiliary.
    ll get_kth_min(ll x, int k) const {
        if (k <= 0 || k > t[0].cnt) return -1;

        int cur = 0;
        ll ret = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            int left_child = t[cur].next[me];
            int right_child = t[cur].next[me ^ 1];
            int left_cnt = left_child ? t[left_child].cnt : 0;

            if (k <= left_cnt) {
                cur = left_child;
            } else {
                k -= left_cnt;
                cur = right_child;
                ret |= (1LL << bit);
            }
        }
        return ret;
    }

    // Problem: Find the MEX (minimum excluded non-negative integer) of `{y ^ x}`
    //          over all elements `y` in the Trie.
    // Idea: A full subtree below `bit` holds exactly `1LL << bit` distinct
    //       values. If the 0-XOR branch is full (`cnt == (1LL << bit)`), the
    //       MEX must have bit `bit` set to 1 so descend into the 1-XOR branch;
    //       otherwise descend into the 0-XOR branch.
    // Traps: UNIQUE ELEMENTS ONLY! Duplicates inflate `cnt` and break the
    //        `cnt == (1LL << bit)` fullness check; always guard inserts with
    //        `if (!count(v)) insert(v);`. Returns 0 if empty.
    // Complexity: Time O(MAX_BIT), Space O(1) auxiliary.
    ll get_mex(ll x) const {
        if (t[0].cnt == 0) return 0;
        if (MAX_BIT < 62 && (ll)t[0].cnt == (1LL << (MAX_BIT + 1))) {
            return (1LL << (MAX_BIT + 1));
        }

        int cur = 0;
        ll ret = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            int nxt_node = t[cur].next[me];
            if (nxt_node && (ll)t[nxt_node].cnt == (1LL << bit)) {
                ret |= (1LL << bit);
                cur = t[cur].next[me ^ 1];
            } else {
                cur = nxt_node;
            }
            if (!cur || t[cur].cnt == 0) break;
        }
        return ret;
    }
};

// ----------------------------------------------------------------------------
// 2. Multi-Root Pooled Binary Trie Merge (Subtree XOR-MEX on Trees)
// ----------------------------------------------------------------------------
// Problem: Maintain one Binary Trie per tree node and merge child Tries into
//          parent Tries to answer subtree XOR-MEX queries for any node `u`.
// Idea: Pool all nodes inside `t` with node 0 as the immutable NULL sentinel.
//       `insert(root, x)` deduplicates `x` within `root`. `merge_tries(u, v)`
//       allocates new nodes on overlap (keeping child roots intact for offline
//       or online queries), deduplicates leaves at `bit < 0`, and recomputes
//       distinct `cnt = t[c0].cnt + t[c1].cnt` bottom-up.
// Traps: Call `insert(trie_root[u], val[u])` BEFORE merging children into `u`
//        (`insert` mutates `root` in-place; merged roots share child subtrees).
//        Lower `MAX_BIT = 19` when values <= 5e5 to save ~3x memory/time.
// Complexity: insert / get_mex O(MAX_BIT), total merge_tries across a tree
//             O(N * MAX_BIT) time and space.
struct BinaryTrieMerge {
    static const int MAX_BIT = 60; // UPDATE: 19 for <= 5e5, 30 for <= 2e9, 60 for <= 2e18

    struct Node {
        int next[2];
        int cnt = 0; // Distinct elements in this subtree

        Node() { memset(next, 0, sizeof next); }
    };

    vector<Node> t;

    BinaryTrieMerge() { t.emplace_back(); } // Node 0: immutable NULL sentinel

    int new_node() {
        t.emplace_back();
        return (int)t.size() - 1;
    }

    // Inserts unique value `x` into `root` (allocates root if 0; skips duplicates)
    void insert(int &root, ll x) {
        if (root) {
            int cur = root;
            bool exists = true;
            for (int bit = MAX_BIT; bit >= 0; --bit) {
                int me = (int)((x >> bit) & 1LL);
                cur = t[cur].next[me];
                if (!cur) {
                    exists = false;
                    break;
                }
            }
            if (exists) return;
        } else {
            root = new_node();
        }

        int cur = root;
        t[cur].cnt++;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            if (!t[cur].next[me]) {
                int nxt = new_node(); // Allocate before indexing t[cur]
                t[cur].next[me] = nxt;
            }
            cur = t[cur].next[me];
            t[cur].cnt++;
        }
    }

    // Non-destructively merges sets `u` and `v` (deduplicating shared values)
    int merge_tries(int u, int v, int bit = MAX_BIT) {
        if (!u || !v) return u | v;
        if (u == v || bit < 0) return u; // Leaf or identical root: already unique

        int u0 = t[u].next[0], u1 = t[u].next[1];
        int v0 = t[v].next[0], v1 = t[v].next[1];
        int new_u = new_node();
        int c0 = merge_tries(u0, v0, bit - 1);
        int c1 = merge_tries(u1, v1, bit - 1);
        t[new_u].next[0] = c0;
        t[new_u].next[1] = c1;
        t[new_u].cnt = t[c0].cnt + t[c1].cnt;
        return new_u;
    }

    // Returns MEX of `{y ^ x}` for all distinct values `y` in `root`
    ll get_mex(int root, ll x) const {
        if (!root || t[root].cnt == 0) return 0;
        if (MAX_BIT < 62 && (ll)t[root].cnt == (1LL << (MAX_BIT + 1))) {
            return (1LL << (MAX_BIT + 1));
        }

        int cur = root;
        ll ret = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            int nxt_node = t[cur].next[me];
            if (nxt_node && (ll)t[nxt_node].cnt == (1LL << bit)) {
                ret |= (1LL << bit);
                cur = t[cur].next[me ^ 1];
            } else {
                cur = nxt_node;
            }
            if (!cur || t[cur].cnt == 0) break;
        }
        return ret;
    }

    void clear() {
        t.assign(1, Node());
    }
};

int main() {
    // 1. Single-root advanced BinaryTrie queries
    BinaryTrie trie;
    vector<ll> vals = {0, 1, 3, 5};
    for (ll v : vals) {
        if (!trie.count(v)) trie.insert(v);
    }

    cout << "count_less_than(x=2, k=4): " << trie.count_less_than(2, 4) << "\n";
    cout << "2nd min XOR with x=2: " << trie.get_kth_min(2, 2) << "\n";
    cout << "MEX with XOR x=0: " << trie.get_mex(0) << "\n";
    cout << "MEX with XOR x=2: " << trie.get_mex(2) << "\n";

    // 2. Multi-root BinaryTrieMerge (tree with duplicate values across nodes)
    // Tree: 1 -> {2, 3}, values: val[1]=0, val[2]=1, val[3]=0
    BinaryTrieMerge pool;
    int r1 = 0, r2 = 0, r3 = 0;
    pool.insert(r1, 0);
    pool.insert(r2, 1);
    pool.insert(r3, 0);
    r1 = pool.merge_tries(r1, r2);
    r1 = pool.merge_tries(r1, r3);

    cout << "Subtree 1 MEX(x=0): " << pool.get_mex(r1, 0) << "\n";
    cout << "Subtree 2 MEX(x=1): " << pool.get_mex(r2, 1) << "\n";
    return 0;
}
