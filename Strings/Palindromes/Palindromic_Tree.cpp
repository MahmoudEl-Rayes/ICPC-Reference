// ============================================================================
// Palindromic Tree (Eertree) with O(1) Rollback
// ============================================================================
// When to use:
//   - Count distinct palindromic substrings (`num - 2`) online.
//   - Count occurrences of EVERY distinct palindrome (`calc_occurrences()`).
//   - Palindromic partitioning / suffix DP via `tree[v].cnt` (number of
//     palindromic suffixes ending at the current position).
//   - DFS on a tree/trie of characters using `add(c)` + `pop()` rollback.
//   - Compare two strings' common palindromes via simultaneous DFS on two trees.
//   - Does NOT support middle-of-string point updates (use `Hashing_LazySegTree.cpp`)
//     or 2D subarray palindrome counts (use `Range_Palindrome_Queries.cpp`).
//
// Complexities (N = |s|, ALPHA = alphabet size):
//   - add(c):              Amortized O(1)
//   - pop():               Strict O(1)
//   - calc_occurrences():  O(N) (call once after building)
//   - total_palindromes(): O(N)
//   - Space:               O(N * ALPHA) (~128 bytes/node for ALPHA = 26;
//                          N = 1e6 -> ~128 MB; use map<int,int> if N > 1e6
//                          under tight memory limits)
//
// Indexing & Traps:
//   - Two dummy roots: node 0 (len = -1, odd root) and node 1 (len = 0, even
//     root). Real distinct palindromes occupy nodes `2 .. num - 1`.
//   - `tree[v].st` and `tree[v].en` are 0-based inclusive bounds of the FIRST
//     occurrence of palindrome `v` in `s`.
//   - Call `calc_occurrences()` ONLY ONCE after all `add()` calls finish;
//     NEVER call `pop()` after `calc_occurrences()` (it mutates `oc`).
//   - `ALPHA` defaults to 26 ('a'..'z'); update `ALPHA` and `base` for other
//     alphabets (e.g., `ALPHA = 256, base = '\0'` for arbitrary bytes).
// ============================================================================

// Problem: Maintain all distinct palindromic substrings of an incrementally
//          grown string (push right + O(1) pop right), their suffix-link counts,
//          and exact occurrence frequencies.
// Idea: Each node represents a unique palindrome; edge `c` wraps a palindrome
//       as `c + P + c`; `link` points to its longest palindromic proper suffix.
//       A LIFO `history` stack records each `add` so `pop()` reverses it in O(1).
// Traps: Update `ALPHA` and `base` to match the input alphabet. Do NOT call
//        `pop()` after `calc_occurrences()`. Call `init()` between independent
//        test cases.
// Complexity: Build O(N) amortized, Rollback O(1), Space O(N * ALPHA).
struct PalindromicTree {
    static const int ALPHA = 26; // UPDATE: 26 ('a'-'z'), 128 (ASCII), 256 (full byte)

    struct Node {
        int len = 0;      // Length of this palindrome
        int link = 0;     // Suffix link (longest palindromic proper suffix)
        int next[ALPHA];  // Trie edges (wrapping with char on both ends)
        int cnt = 0;      // Number of palindromic suffixes ending at this node
        int oc = 0;       // Direct hits; total occurrences after calc_occurrences()
        int st = -1, en = -1; // 0-based inclusive bounds of first occurrence

        Node() {
            memset(next, 0, sizeof(next));
        }
    };

    struct History {
        int old_last;
        int new_node_idx;
        int par;
        int ch;
    };

    int num = 0, last = 1, len_s = 0;
    string s;
    vector<Node> tree;
    vector<History> history;
    vector<int> char_node; // char_node[i] = node of longest palindromic suffix ending at i

    PalindromicTree() {
        init();
    }

    void init(int expected_n = 0) {
        num = 2;
        last = 1;
        len_s = 0;
        s.clear();
        tree.clear();
        history.clear();
        char_node.clear();
        if (expected_n > 0) {
            s.reserve(expected_n);
            tree.reserve(expected_n + 3);
            history.reserve(expected_n);
            char_node.reserve(expected_n);
        }

        tree.emplace_back(); // Node 0: odd root (len = -1)
        tree.emplace_back(); // Node 1: even root (len = 0)
        tree[0].len = -1; tree[0].link = 0;
        tree[1].len = 0;  tree[1].link = 0;
    }

    int get_link(int v) const {
        while (true) {
            int pos = len_s - 1 - tree[v].len;
            if (pos >= 0 && s[pos] == s[len_s]) break;
            v = tree[v].link;
        }
        return v;
    }

    // Appends char `c`; returns true iff a NEW distinct palindrome was created
    bool add(char c, char base = 'a') {
        int ch = c - base;

        s.push_back(c);
        int cur = get_link(last);
        int exist = tree[cur].next[ch];

        History h;
        h.old_last = last;
        h.ch = ch;
        bool created = false;

        if (!exist) {
            int now = num++;
            tree.emplace_back();
            tree[now].len = tree[cur].len + 2;
            tree[now].en = len_s;
            tree[now].st = len_s - tree[now].len + 1;
            tree[now].oc = 1;

            if (tree[now].len == 1) {
                tree[now].link = 1;
            } else {
                tree[now].link = tree[get_link(tree[cur].link)].next[ch];
            }

            tree[now].cnt = 1 + tree[tree[now].link].cnt;
            tree[cur].next[ch] = now;

            h.new_node_idx = now;
            h.par = cur;
            last = now;
            created = true;
        } else {
            h.new_node_idx = 0;
            h.par = -1;
            last = exist;
            tree[last].oc++;
        }

        history.push_back(h);
        char_node.push_back(last);
        len_s++;
        return created;
    }

    // Removes the last added character in strict O(1) (rollback for DFS)
    void pop() {
        if (history.empty()) return;
        History h = history.back();
        history.pop_back();
        char_node.pop_back();
        s.pop_back();

        if (h.new_node_idx == 0) {
            tree[last].oc--;
        } else {
            num--;
            tree.pop_back();
            tree[h.par].next[h.ch] = 0;
        }

        last = h.old_last;
        len_s--;
    }

    // Propagates exact frequencies down suffix links; call ONCE after all adds
    void calc_occurrences() {
        for (int i = num - 1; i >= 2; i--) {
            tree[tree[i].link].oc += tree[i].oc;
        }
    }

    // Total number of palindromic substrings (exact both before and after calc_occurrences)
    ll total_palindromes() const {
        ll ans = 0;
        for (int i = 0; i < len_s; ++i) {
            ans += tree[char_node[i]].cnt;
        }
        return ans;
    }

    int distinct_palindromes() const {
        return num - 2;
    }
};

int main() {
    string s = "abacaba";
    PalindromicTree pt;
    pt.init((int)s.size());

    for (char c : s) pt.add(c);

    // Demonstrate O(1) rollback before calc_occurrences()
    pt.add('z');
    pt.pop();

    pt.calc_occurrences();
    cout << "Distinct palindromes: " << pt.distinct_palindromes() << "\n";
    cout << "Total palindromes: " << pt.total_palindromes() << "\n";
    for (int i = 2; i < pt.num; i++) {
        cout << "  " << s.substr(pt.tree[i].st, pt.tree[i].len)
             << " -> occ = " << pt.tree[i].oc << "\n";
    }
    return 0;
}
