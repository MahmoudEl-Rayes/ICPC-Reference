// ============================================================================
// Advanced String Trie Toolkit (Order Stats, Wildcards, Games, Persistent/Merge)
// ============================================================================
// When to use:
//   - K-th lexicographical string in a dynamic multiset: `get_kth`.
//   - Longest dictionary word that is a prefix of S (greedy/DP):
//     `longest_word_match`.
//   - Single-char wildcard '.' matching (few wildcards W): `match_pattern`.
//   - Optimal two-player prefix-building games (CF 455B): `dfs_game`.
//   - Subarray [L, R] prefix frequency queries on a static array of strings:
//     `TriePool::insert_persistent`.
//   - Subtree string queries on a tree (DSU on strings):
//     `TriePool::merge_tries`.
//
// Complexities (L = |S|, V <= 1 + sum(|S_i|), ALPHA = alphabet size):
//   - get_kth:            O(L * ALPHA)
//   - longest_word_match: O(L)
//   - match_pattern:      O(ALPHA^W * L) worst case (W = count of '.')
//   - dfs_game:           O(V * ALPHA)
//   - insert_persistent:  O(L) time and O(L) new nodes per insertion
//   - merge_tries:        O(sum(|S_i|) * ALPHA) total across an entire tree
//   - Space:              O(V * ALPHA) (~112 bytes/node for ALPHA = 26)
//
// Indexing & Traps:
//   - `StringTrie` (Section 1) uses root 0 for single-trie operations.
//   - `TriePool` (Section 2) reserves node 0 as the immutable NULL/empty
//     sentinel; every non-empty root returned by `insert_persistent` is >= 1.
//   - Never call `merge_tries` on two persistent versions that share nodes
//     (`merge_tries` mutates `u` in-place); merge only disjoint roots.
//   - Update `ALPHA` and `BASE` to match your input alphabet.
// ============================================================================

// ----------------------------------------------------------------------------
// 1. Single-Root Advanced StringTrie
// ----------------------------------------------------------------------------
// Problem: Dynamic dictionary supporting K-th lexicographical order statistics,
//          longest prefix word matching, '.' wildcard search, and optimal
//          two-player Trie games.
// Idea: Extend `StringTrie` nodes with `can_win` / `can_lose` game-DP flags
//       while keeping root 0 and `prefix_cnt` / `word_cnt` invariants intact.
// Traps: Update `ALPHA` and `BASE` to match the input alphabet. Re-run
//        `dfs_game(0)` after mutating the Trie with `insert`/`erase`.
// Complexity: Core ops O(|S|), Space O(V * ALPHA).
struct StringTrie {
    static const int ALPHA = 26;  // UPDATE: alphabet size (26 'a'-'z', 10 '0'-'9')
    static const char BASE = 'a'; // UPDATE: smallest character in alphabet

    inline int get_id(char c) const { return c - BASE; }

    struct Node {
        int next[ALPHA];
        int word_cnt = 0;   // Frequency of exact word matches ending here
        int prefix_cnt = 0; // Number of words sharing this prefix path
        bool can_win = false;
        bool can_lose = false;

        Node() { memset(next, 0, sizeof next); }
    };

    vector<Node> t;

    StringTrie() { t.emplace_back(); }

    void insert(const string &s) {
        int cur = 0;
        t[cur].prefix_cnt++;
        for (char c : s) {
            int ch = get_id(c);
            if (!t[cur].next[ch]) {
                int nxt = (int)t.size();
                t[cur].next[ch] = nxt;
                t.emplace_back();
            }
            cur = t[cur].next[ch];
            t[cur].prefix_cnt++;
        }
        t[cur].word_cnt++;
    }

    bool search(const string &s) const {
        int cur = 0;
        for (char c : s) {
            int nxt = t[cur].next[get_id(c)];
            if (!nxt || t[nxt].prefix_cnt == 0) return false;
            cur = nxt;
        }
        return t[cur].word_cnt > 0;
    }

    void erase(const string &s) {
        if (!search(s)) return;
        int cur = 0;
        t[cur].prefix_cnt--;
        for (char c : s) {
            cur = t[cur].next[get_id(c)];
            t[cur].prefix_cnt--;
        }
        t[cur].word_cnt--;
    }

    int count_prefix(const string &pref) const {
        int cur = 0;
        for (char c : pref) {
            int nxt = t[cur].next[get_id(c)];
            if (!nxt || t[nxt].prefix_cnt == 0) return 0;
            cur = nxt;
        }
        return t[cur].prefix_cnt;
    }

    void clear() {
        t.assign(1, Node());
    }

    // Problem: Return the 1-based K-th lexicographically smallest string among
    //          all strings currently in the Trie (respecting multiplicities).
    // Idea: Order-statistic walk. If `k <= word_cnt`, the answer ends here.
    //       Otherwise subtract `word_cnt` and scan children `0..ALPHA-1`,
    //       descending into the first branch with `prefix_cnt >= k` or
    //       skipping the entire branch in O(1) by subtracting its `prefix_cnt`.
    // Traps: Returns "" if `k <= 0` or `k > t[0].prefix_cnt`. If "" can be in
    //        the Trie, check `1 <= k && k <= t[0].prefix_cnt` before calling.
    // Complexity: Time O(|ans| * ALPHA), Space O(|ans|).
    string get_kth(int k) const {
        if (k <= 0 || k > t[0].prefix_cnt) return "";

        int cur = 0;
        string res = "";

        while (k > 0) {
            if (k <= t[cur].word_cnt) {
                return res;
            }
            k -= t[cur].word_cnt;

            bool moved = false;
            for (int i = 0; i < ALPHA; i++) {
                int nxt = t[cur].next[i];
                if (nxt && t[nxt].prefix_cnt > 0) {
                    if (k <= t[nxt].prefix_cnt) {
                        res.push_back((char)(BASE + i));
                        cur = nxt;
                        moved = true;
                        break;
                    } else {
                        k -= t[nxt].prefix_cnt;
                    }
                }
            }
            if (!moved) break;
        }
        return res;
    }

    // Problem: Find the longest prefix of `s` that exists as an exact complete
    //          word in the dictionary (used in greedy parsing / Word Break DP).
    // Idea: Walk `s` down the Trie while `prefix_cnt > 0`, recording `best_len`
    //       whenever `word_cnt > 0`, then slice `s.substr(0, best_len)` once.
    // Traps: Stops at the first missing edge or out-of-alphabet character.
    //        Returns "" if no non-empty dictionary word is a prefix of `s`.
    // Complexity: Time O(|s|), Space O(|s|) for returned string.
    string longest_word_match(const string &s) const {
        int cur = 0;
        int best_len = 0;

        for (int i = 0; i < (int)s.size(); i++) {
            int nxt = t[cur].next[get_id(s[i])];
            if (!nxt || t[nxt].prefix_cnt == 0) break;

            cur = nxt;
            if (t[cur].word_cnt > 0) {
                best_len = i + 1;
            }
        }
        return s.substr(0, best_len);
    }

    // Problem: Check whether any word currently in the Trie matches `pattern`,
    //          where '.' matches any single alphabet character.
    // Idea: Recursive DFS over `pattern[idx]`: take the single edge for a
    //       literal character, or branch across all active children for '.'.
    // Traps: '.' is reserved as wildcard. Exponential if `pattern` has many '.'.
    // Complexity: Time O(ALPHA^W * |pattern|) worst case, Space O(|pattern|).
    bool match_pattern(const string &pattern) const {
        return dfs_match(0, 0, pattern);
    }

    bool dfs_match(int u, int idx, const string &pattern) const {
        if (idx == (int)pattern.size()) return t[u].word_cnt > 0;

        char c = pattern[idx];
        if (c != '.') {
            int nxt = t[u].next[get_id(c)];
            if (nxt && t[nxt].prefix_cnt > 0) {
                return dfs_match(nxt, idx + 1, pattern);
            }
            return false;
        } else {
            for (int i = 0; i < ALPHA; i++) {
                int nxt = t[u].next[i];
                if (nxt && t[nxt].prefix_cnt > 0) {
                    if (dfs_match(nxt, idx + 1, pattern)) return true;
                }
            }
            return false;
        }
    }

    // Problem: Two players alternate appending characters to an initially empty
    //          string so it stays a valid Trie prefix; unable to move loses.
    //          Compute `can_win` and `can_lose` (CF 455B: K consecutive games).
    // Idea: Tree DP on active Trie nodes (`prefix_cnt > 0`). A leaf has no
    //       moves -> `can_win = false, can_lose = true`. Otherwise `can_win` is
    //       true iff any child has `!can_win`, and `can_lose` iff any child has
    //       `!can_lose`. For K rounds (loser starts next): P1 wins iff
    //       `can_win && (can_lose || K % 2 == 1)`.
    // Traps: Must re-run `dfs_game(0)` after any `insert` or `erase`.
    // Complexity: Time O(V * ALPHA), Space O(L_max) recursion depth.
    void dfs_game(int u = 0) {
        bool is_leaf = true;
        t[u].can_win = false;
        t[u].can_lose = false;

        for (int i = 0; i < ALPHA; i++) {
            int nxt = t[u].next[i];
            if (nxt && t[nxt].prefix_cnt > 0) {
                is_leaf = false;
                dfs_game(nxt);
                if (!t[nxt].can_win) t[u].can_win = true;
                if (!t[nxt].can_lose) t[u].can_lose = true;
            }
        }

        if (is_leaf) {
            t[u].can_win = false;
            t[u].can_lose = true;
        }
    }
};

// ----------------------------------------------------------------------------
// 2. Multi-Root Pooled Trie (Persistence & Trie Merge)
// ----------------------------------------------------------------------------
// Problem: Support (a) persistent versioned Trie insertions for subarray [L, R]
//          prefix queries, and (b) destructive Trie merging for subtree string
//          queries (DSU on strings).
// Idea: Keep all nodes in one pool `t` where node 0 is the immutable NULL /
//       empty-trie sentinel (`prefix_cnt = 0, next[] = 0`). `insert_persistent`
//       path-copies nodes from `old_root` into a new root >= 1. `merge_tries`
//       recursively merges overlapping nodes and attaches disjoint subtrees in
//       O(1) via `if (!u || !v)`.
// Traps: Never mutate node 0. Do NOT pass two persistent roots sharing nodes
//        into `merge_tries` (it mutates `u` in-place); for tree merging, build
//        independent roots starting from 0. Reserve `t` if V is large.
// Complexity: insert_persistent O(|S|), merge_tries O(sum |S| * ALPHA) total,
//             count_prefix O(|pref|), Space O(V * ALPHA).
struct TriePool {
    static const int ALPHA = 26;  // UPDATE: alphabet size (26 'a'-'z', 10 '0'-'9')
    static const char BASE = 'a'; // UPDATE: smallest character in alphabet

    inline int get_id(char c) const { return c - BASE; }

    struct Node {
        int next[ALPHA];
        int word_cnt = 0;
        int prefix_cnt = 0;

        Node() { memset(next, 0, sizeof next); }
    };

    vector<Node> t;

    TriePool() { t.emplace_back(); } // Node 0: immutable NULL / empty sentinel

    // Returns new root index after inserting `s` into `old_root` without
    // modifying `old_root`. Pass `old_root = 0` for an empty Trie.
    int insert_persistent(int old_root, const string &s) {
        int new_root = (int)t.size();
        Node root_copy = t[old_root]; // Copy by value before push_back reallocation
        t.push_back(root_copy);

        int cur = new_root;
        t[cur].prefix_cnt++;

        for (char c : s) {
            int ch = get_id(c);
            int old_child = t[cur].next[ch];
            int new_child = (int)t.size();
            if (old_child) {
                Node child_copy = t[old_child];
                t.push_back(child_copy);
            } else {
                t.emplace_back();
            }
            t[cur].next[ch] = new_child;
            cur = new_child;
            t[cur].prefix_cnt++;
        }
        t[cur].word_cnt++;
        return new_root;
    }

    // Destructively merges two disjoint Trie roots `u` and `v`; returns merged root
    int merge_tries(int u, int v) {
        if (!u || !v) return u | v;
        if (u == v) return u;

        t[u].word_cnt += t[v].word_cnt;
        t[u].prefix_cnt += t[v].prefix_cnt;

        for (int i = 0; i < ALPHA; i++) {
            t[u].next[i] = merge_tries(t[u].next[i], t[v].next[i]);
        }
        return u;
    }

    // Counts words with prefix `pref` in the Trie rooted at `root`.
    // Subarray [L, R] query: count_prefix(roots[R], P) - count_prefix(roots[L-1], P).
    int count_prefix(int root, const string &pref) const {
        if (!root) return 0;
        int cur = root;
        for (char c : pref) {
            int ch = get_id(c);
            cur = t[cur].next[ch];
            if (!cur) return 0;
        }
        return t[cur].prefix_cnt;
    }

    void clear() {
        t.assign(1, Node());
    }
};

int main() {
    // 1. Single-root advanced operations
    StringTrie trie;
    trie.insert("app");
    trie.insert("apple");
    trie.insert("banana");
    trie.insert("band");

    cout << "2nd word: " << trie.get_kth(2) << "\n";
    cout << "longest_word_match('applepie'): " << trie.longest_word_match("applepie") << "\n";
    cout << "match_pattern('b.n.'): " << trie.match_pattern("b.n.") << "\n";

    trie.dfs_game(0);
    cout << "Game root can_win=" << trie.t[0].can_win
         << " can_lose=" << trie.t[0].can_lose << "\n";

    // 2. Persistent subarray prefix queries
    TriePool pool;
    vector<string> arr = {"apple", "app", "banana", "apricot"};
    vector<int> roots(arr.size() + 1, 0);
    for (int i = 0; i < (int)arr.size(); i++) {
        roots[i + 1] = pool.insert_persistent(roots[i], arr[i]);
    }
    // Query [2..4] (1-based: "app", "banana", "apricot") for prefix "ap"
    int cnt_range = pool.count_prefix(roots[4], "ap") - pool.count_prefix(roots[1], "ap");
    cout << "Range [2..4] prefix 'ap': " << cnt_range << "\n";

    // 3. Disjoint Trie merge (DSU on strings)
    TriePool merge_pool;
    int r1 = merge_pool.insert_persistent(0, "cat");
    r1 = merge_pool.insert_persistent(r1, "car");
    int r2 = merge_pool.insert_persistent(0, "cart");
    r2 = merge_pool.insert_persistent(r2, "dog");
    int merged = merge_pool.merge_tries(r1, r2);
    cout << "Merged prefix 'ca': " << merge_pool.count_prefix(merged, "ca") << "\n";
    return 0;
}
