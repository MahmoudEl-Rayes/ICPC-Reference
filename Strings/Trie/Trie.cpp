// ============================================================================
// String Trie (Prefix Tree)
// ============================================================================
// When to use:
//   - Dynamic dictionary of strings over a small alphabet (V * ALPHA <= 2e7,
//     where V <= 1 + sum(|S_i|)).
//   - Exact word lookup, duplicate-aware insert/erase, prefix frequency
//     counting, and lexicographical autocomplete via DFS.
//   - Unique substrings of a small string (N <= 2000): insert all suffixes;
//     total non-root nodes (`t.size() - 1`) equals distinct substrings.
//     For N > 2000, use Suffix Array / Suffix Automaton instead.
//   - For multi-pattern streaming search in a text, use Aho-Corasick.
//
// Complexities (L = |S|, V <= 1 + sum(|S_i|), ALPHA = alphabet size):
//   - insert / erase / search / count_prefix: O(L)
//   - print_auto:                             O(|pref| + output_chars * ALPHA)
//   - clear:                                  O(1) amortized
//   - Space:                                  O(V * ALPHA) (~112 bytes/node
//                                             for ALPHA = 26; V = 1e6 -> ~112 MB)
//
// Indexing & Traps:
//   - Root is always node 0; `next[ch] == 0` means no child edge.
//   - `erase(s)` checks `search(s)` first, so erasing absent words is safe.
//   - Update `ALPHA` and `BASE` to match your input alphabet.
//   - Empty string "" is supported (`t[0].word_cnt` tracks exact empty words,
//     `t[0].prefix_cnt` tracks total words currently in the Trie).
//   - Multi-testcase: call `trie.clear()` or construct a fresh `StringTrie`.
// ============================================================================

// Problem: Maintain a dynamic multiset of strings supporting insertion,
//          safe deletion, exact search, prefix frequency counting, and
//          lexicographical autocomplete.
// Idea: Store a rooted tree in `vector<Node> t` where each edge represents one
//       character in `[0, ALPHA - 1]`. Each node tracks `word_cnt` (words
//       ending here) and `prefix_cnt` (words in its subtree). Lexicographical
//       DFS over `0..ALPHA-1` prints matching words in sorted order.
// Traps: `ALPHA` and `BASE` must cover all valid input characters. Erased
//        nodes remain allocated with `prefix_cnt == 0`, so traversals must
//        check `t[nxt].prefix_cnt > 0`.
// Complexity: O(|S|) per insert/erase/search/count_prefix, Space O(V * ALPHA).
struct StringTrie {
    static const int ALPHA = 26;  // UPDATE: alphabet size (26 'a'-'z', 10 '0'-'9')
    static const char BASE = 'a'; // UPDATE: smallest character in alphabet

    inline int get_id(char c) const { return c - BASE; }

    struct Node {
        int next[ALPHA];
        int word_cnt = 0;   // Frequency of exact word matches ending here
        int prefix_cnt = 0; // Number of words sharing this prefix path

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

    // Returns true if the exact string currently exists in the Trie
    bool search(const string &s) const {
        int cur = 0;
        for (char c : s) {
            int nxt = t[cur].next[get_id(c)];
            if (!nxt || t[nxt].prefix_cnt == 0) return false;
            cur = nxt;
        }
        return t[cur].word_cnt > 0;
    }

    // Safely removes one occurrence of `s` (no-op if `s` does not exist)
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

    // Returns the number of words that start with `pref`
    int count_prefix(const string &pref) const {
        int cur = 0;
        for (char c : pref) {
            int nxt = t[cur].next[get_id(c)];
            if (!nxt || t[nxt].prefix_cnt == 0) return 0;
            cur = nxt;
        }
        return t[cur].prefix_cnt;
    }

    // Prints all words starting with `pref` in lexicographical order
    void print_auto(const string &pref) const {
        int cur = 0;
        for (char c : pref) {
            int nxt = t[cur].next[get_id(c)];
            if (!nxt || t[nxt].prefix_cnt == 0) {
                cout << "No match.\n";
                return;
            }
            cur = nxt;
        }
        if (t[cur].prefix_cnt == 0) {
            cout << "No match.\n";
            return;
        }
        string current_str = pref;
        dfs(cur, current_str);
    }

    // Internal DFS helper for lexicographical autocomplete
    void dfs(int u, string &s) const {
        for (int i = 0; i < t[u].word_cnt; i++) {
            cout << s << '\n';
        }
        for (int i = 0; i < ALPHA; ++i) {
            int nxt = t[u].next[i];
            if (nxt && t[nxt].prefix_cnt > 0) {
                s.push_back((char)(BASE + i));
                dfs(nxt, s);
                s.pop_back();
            }
        }
    }

    // Resets the Trie for multiple test cases
    void clear() {
        t.assign(1, Node());
    }
};

int main() {
    StringTrie trie;
    trie.insert("hello");
    trie.insert("help");
    trie.insert("hello");
    trie.insert("hero");

    cout << "count_prefix('hel'): " << trie.count_prefix("hel") << "\n";
    cout << "search('help'): " << trie.search("help") << "\n";
    cout << "search('hel'): " << trie.search("hel") << "\n";

    trie.erase("hello");
    trie.erase("missing"); // Safe no-op

    cout << "Autocomplete 'he':\n";
    trie.print_auto("he");

    trie.clear();
    cout << "After clear, count_prefix(''): " << trie.count_prefix("") << "\n";
    return 0;
}
