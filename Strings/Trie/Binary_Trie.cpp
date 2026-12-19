// ============================================================================
// Binary Trie (60-Bit XOR Trie)
// ============================================================================
// When to use:
//   - Dynamic multiset of non-negative integers supporting max/min XOR queries,
//     sliding-window XOR (with insert/erase), and exact element frequency.
//   - Covers [0, (1LL << (MAX_BIT + 1)) - 1] (default MAX_BIT = 60 -> ~2.3e18).
//   - Lower `MAX_BIT = 30` (for values <= 2e9) or `MAX_BIT = 19` (for <= 1e6)
//     to cut time and memory by 2x-3x when constraints are tight.
//
// Complexities (B = MAX_BIT + 1, N = total insertions):
//   - insert / erase / count / get_mx / get_min: O(B)
//   - clear:                                     O(1) amortized
//   - Space:                                     O(N * B) (~12 bytes/node;
//                                                N = 2e5, B = 61 -> ~146 MB;
//                                                N = 2e5, B = 31 -> ~74 MB)
//
// Indexing & Traps:
//   - Root is always node 0; `next[b] == 0` means no child edge.
//   - Valid inputs satisfy `0 <= x < (1LL << (MAX_BIT + 1))`.
//   - `erase(x)` checks `count(x) > 0` first so `cnt` can never go negative.
//   - `get_mx(x)` and `get_min(x)` return -1 when the Trie is empty.
//   - Multi-testcase: call `trie.clear()` or construct a fresh `BinaryTrie`.
// ============================================================================

// Problem: Maintain a dynamic multiset of non-negative 64-bit integers with
//          O(MAX_BIT) insertion, safe deletion, exact frequency lookup, and
//          maximum / minimum XOR queries against a query value `x`.
// Idea: Store binary representations from MSB (`MAX_BIT`) down to LSB (`0`) in
//       a dynamic node pool `t`. Each node maintains `cnt` (active numbers in
//       its subtree). Greedy MSB-to-LSB traversal picks `bit ^ 1` to maximize
//       XOR (`get_mx`) or `bit` to minimize XOR (`get_min`).
// Traps: `MAX_BIT` must not exceed 62 (signed `1LL << 63` is UB). Erased nodes
//        remain allocated with `cnt == 0`, so queries check `t[nxt].cnt > 0`.
// Complexity: O(MAX_BIT) per operation, Space O(N * MAX_BIT).
struct BinaryTrie {
    static const int MAX_BIT = 60; // UPDATE: 60 for <= 2e18, 30 for <= 2e9, 19 for <= 1e6

    struct Node {
        int next[2];
        int cnt = 0; // Active numbers passing through this node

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

    // Returns exact multiplicity of `x` currently in the Trie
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

    // Safely removes one occurrence of `x` (no-op if `x` is absent)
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

    // Returns max(x ^ y) over all y in the Trie, or -1 if empty
    ll get_mx(ll x) const {
        if (t[0].cnt == 0) return -1;
        int cur = 0;
        ll ret = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            int flipped = me ^ 1;
            int nxt_node = t[cur].next[flipped];
            if (nxt_node && t[nxt_node].cnt > 0) {
                cur = nxt_node;
                ret |= (1LL << bit);
            } else {
                cur = t[cur].next[me];
            }
        }
        return ret;
    }

    // Returns min(x ^ y) over all y in the Trie, or -1 if empty
    ll get_min(ll x) const {
        if (t[0].cnt == 0) return -1;
        int cur = 0;
        ll ret = 0;
        for (int bit = MAX_BIT; bit >= 0; --bit) {
            int me = (int)((x >> bit) & 1LL);
            int nxt_node = t[cur].next[me];
            if (nxt_node && t[nxt_node].cnt > 0) {
                cur = nxt_node;
            } else {
                cur = t[cur].next[me ^ 1];
                ret |= (1LL << bit);
            }
        }
        return ret;
    }

    // Resets the Trie for multiple test cases
    void clear() {
        t.assign(1, Node());
    }
};

int main() {
    BinaryTrie trie;
    ll big = (1LL << 60) + 5;
    trie.insert(3);
    trie.insert(10);
    trie.insert(10);
    trie.insert(big);

    cout << "count(10): " << trie.count(10) << "\n";
    cout << "get_mx(5): " << trie.get_mx(5) << "\n";
    cout << "get_min(5): " << trie.get_min(5) << "\n";

    trie.erase(10);
    trie.erase(999); // Safe no-op
    cout << "count(10) after erase: " << trie.count(10) << "\n";

    trie.clear();
    cout << "get_mx after clear: " << trie.get_mx(5) << "\n";
    return 0;
}
