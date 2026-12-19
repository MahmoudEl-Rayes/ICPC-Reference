// ============================================================================
// Aho-Corasick Automaton (Small Alphabet Deterministic DFA)
// ============================================================================
// When to use:
//   - Use this dense DFA version when V * alpha <= 2e7 (<= 1e7 if using
//     `#define int long long`), where V <= 1 + sum(|P_i|).
//   - If V * alpha is larger (or integer arrays / Unicode), use
//     `AhoCorasick (for large alphabet).cpp`.
//
// Complexities (V <= 1 + sum(|P_i|), alpha = alphabet size):
//   - add(s, pattern_idx, w):  O(|s|)
//   - build():                 O(V * alpha)
//   - build_euler_tour():      O(V)
//   - advance(u, c):           O(1)
//   - count_occurrences():     O(|T| + V) via Reverse BFS (ALWAYS use for counts)
//   - count_weighted():        O(|T|) via BFS-propagated `val`
//   - get_match_indices():     O(|T| + matches) [Worst O(|T| * sqrt(sum |P|))
//                              distinct, O(|T| * P) if duplicate patterns exist]
// Space Complexity:            O(V * alpha)
//
// Memory Check:
//   - alpha = 26 -> ~230 bytes/node (V = 5e5 -> ~115 MB).
//   - If V = 1e6 under 256 MB: delete `next[]`, store Trie edges directly in
//     `go[]`, and remove unused `out`, `adj`, `st`, `en`.
//
// Included Techniques:
//   1. Failure Tree & Euler Tour: `st[u]`/`en[u]` are 0-based HALF-OPEN
//      [st[u], en[u]) -> inclusive subtree is [st[u], en[u] - 1].
//      (For 1-based BIT, pass st[u] + 1 and en[u]).
//   2. Dictionary Link (`out_link`): jumps directly to nearest pattern ancestor.
//   3. State Poisoning (`is_end |= t[link].is_end`): marks forbidden suffixes.
//   4. Weighted Propagation (`val += t[link].val`): O(1) total match weight/count.
//   5. Reverse BFS (`rev_bfs`): linear Fail Tree propagation without `out_link`.
//
// Usage:
//   AhoCorasick ac;
//   for (int i = 0; i < m; i++) ac.add(pat[i], i);
//   ac.build();
//   vector<ll> cnt = count_occurrences(ac, text, m);
//   ll total_w = count_weighted(ac, text);
//   int nxt = ac.advance(cur_state, ch);
//   if (!ac.t[nxt].is_end) { /* safe non-forbidden state */ }
//   ac.build_euler_tour(); // subtree of pattern i: [ac.st[p], ac.en[p] - 1]
//                          // where p = ac.end_node[i]
//
// Critical Traps:
//   - Empty patterns "" are ignored by `add()` (prevents poisoning root 0);
//     handle empty patterns separately if the problem allows them.
//   - Update `alpha` and `get_id(c)` to match your input alphabet.
//   - Duplicate patterns share `end_node[pattern_idx]`; handled safely via `out`
//     and `val += w`.
//   - Forgetting `ac.build()` silently gives WA (all links and transitions stay 0).
//   - Multi-testcase: construct a fresh `AhoCorasick ac;` per test case.
// ============================================================================

// Problem: Multi-pattern string matching, forbidden-state DP, weighted match
//          counting, and Failure Tree subtree queries over a small alphabet.
// Idea: Build a Trie of patterns, then BFS to construct failure links `link`,
//       complete DFA transitions `go[alpha]`, dictionary links `out_link`,
//       poisoned states `is_end`, propagated weights `val`, and `rev_bfs`.
// Traps: `alpha` and `get_id(c)` must match the input alphabet. Empty patterns
//        are ignored in `add()`.
// Complexity: Build O(V * alpha), Advance O(1), Space O(V * alpha).
struct AhoCorasick {
    static const int alpha = 26; // UPDATE: 26 ('a'-'z'), 10 ('0'-'9'), 52 (letters), 128 (ASCII)

    inline int get_id(char c) const {
        return c - 'a'; // UPDATE: map input char to [0, alpha - 1]
    }

    struct Node {
        int next[alpha];    // Original Trie edges
        int go[alpha];      // Complete DFA transitions (Trie + Failure links)
        int link = 0;       // Longest strict suffix that exists in Trie
        int out_link = 0;   // Nearest strict ancestor that is an exact pattern match
        int len = 0;        // Depth in Trie (exact length of any pattern ending here)
        bool is_end = false;
        ll val = 0;         // UPDATE: total weight/count of all suffix patterns (BFS-propagated)
        vector<int> out;    // IDs of patterns that exactly end at this node

        Node() {
            memset(next, 0, sizeof next);
            memset(go, 0, sizeof go);
        }
    };

    vector<Node> t;
    vector<int> rev_bfs;    // Reverse topological order for Fail Tree propagation
    vector<int> end_node;   // end_node[pattern_idx] = terminal Trie node

    // Euler Tour for Failure Tree subtree queries: [st[u], en[u] - 1]
    vector<vector<int>> adj;
    vector<int> st, en;
    int timer = 0;

    AhoCorasick() {
        t.emplace_back(); // Root node at index 0
    }

    void add(const string &s, int pattern_idx, ll w = 1) {
        if (s.empty()) return;
        int cur = 0;
        for (char c : s) {
            int ch = get_id(c);
            if (!t[cur].next[ch]) {
                int nxt = (int)t.size();
                t[cur].next[ch] = nxt;
                t.emplace_back();
                t[nxt].len = t[cur].len + 1;
            }
            cur = t[cur].next[ch];
        }
        t[cur].is_end = true;
        t[cur].val += w; // UPDATE: accumulate pattern weight (default w = 1)
        t[cur].out.push_back(pattern_idx);
        if (pattern_idx >= (int)end_node.size()) end_node.resize(pattern_idx + 1, 0);
        end_node[pattern_idx] = cur;
    }

    void build() {
        int sz = (int)t.size();
        adj.assign(sz, vector<int>());
        rev_bfs.clear();
        rev_bfs.reserve(sz);

        queue<int> q;
        q.push(0);

        while (!q.empty()) {
            int u = q.front();
            q.pop();
            rev_bfs.push_back(u);

            for (int c = 0; c < alpha; ++c) {
                int v = t[u].next[c];
                if (v) {
                    t[v].link = u ? t[t[u].link].go[c] : 0;
                    adj[t[v].link].push_back(v);
                    t[v].is_end |= t[t[v].link].is_end;
                    t[v].val += t[t[v].link].val;
                    t[v].out_link = !t[t[v].link].out.empty() ? t[v].link : t[t[v].link].out_link;
                    t[u].go[c] = v;
                    q.push(v);
                } else {
                    t[u].go[c] = u ? t[t[u].link].go[c] : 0;
                }
            }
        }
    }

    inline int advance(int u, char c) const {
        return t[u].go[get_id(c)];
    }

    // Returns 0-based starting indices of all matches (only use if positions are needed!)
    vector<vector<int>> get_match_indices(const string &text, int num_patterns) const {
        vector<vector<int>> res(num_patterns);
        int u = 0;
        for (int i = 0; i < (int)text.size(); ++i) {
            u = advance(u, text[i]);
            int temp = u;
            while (temp > 0) {
                for (int pat_idx : t[temp].out) {
                    res[pat_idx].push_back(i - t[temp].len + 1);
                }
                temp = t[temp].out_link;
            }
        }
        return res;
    }

    void build_euler_tour() {
        st.assign(t.size(), 0);
        en.assign(t.size(), 0);
        timer = 0;
        dfs_euler(0);
    }

    void dfs_euler(int u) {
        st[u] = timer++;
        for (int v : adj[u]) {
            dfs_euler(v);
        }
        en[u] = timer; // Subtree of `u` is [st[u], en[u] - 1]
    }
};

// Problem: Count exact occurrences of every pattern `[0..num_patterns-1]` in `text`.
// Idea: Walk `text` incrementing `freq[u]` at each visited state, then push
//       frequencies bottom-up along `link` in `rev_bfs` order so each node
//       accumulates its entire Failure Tree subtree.
// Traps: Requires `ac.build()` beforehand. Duplicate patterns share a node and
//        each receives the full count via `t[node].out`.
// Complexity: Time O(|text| + V), Space O(V + num_patterns).
vector<ll> count_occurrences(const AhoCorasick &ac, const string &text, int num_patterns) {
    vector<ll> freq(ac.t.size(), 0);
    int u = 0;
    for (char c : text) {
        u = ac.advance(u, c);
        freq[u]++;
    }

    for (int i = (int)ac.rev_bfs.size() - 1; i >= 1; i--) {
        int node = ac.rev_bfs[i];
        freq[ac.t[node].link] += freq[node];
    }

    vector<ll> ans(num_patterns, 0);
    for (int node = 1; node < (int)ac.t.size(); node++) {
        for (int pattern_idx : ac.t[node].out) {
            ans[pattern_idx] = freq[node];
        }
    }
    return ans;
}

// Problem: Compute the total weighted sum of all pattern occurrences in `text`.
// Idea: `ac.build()` pre-propagates `val += t[link].val` down the Failure Tree,
//       so summing `ac.t[u].val` at each text character counts all suffix matches.
// Traps: Requires `ac.build()` beforehand; uses `ll` to avoid 32-bit overflow.
// Complexity: Time O(|text|), Space O(1) auxiliary.
ll count_weighted(const AhoCorasick &ac, const string &text) {
    ll total = 0;
    int u = 0;
    for (char c : text) {
        u = ac.advance(u, c);
        total += ac.t[u].val;
    }
    return total;
}

int main() {
    vector<string> pats = {"he", "she", "his", "hers", "he"};
    AhoCorasick ac;
    for (int i = 0; i < (int)pats.size(); i++) {
        ac.add(pats[i], i, i + 1);
    }
    ac.build();
    ac.build_euler_tour();

    string text = "ushers";
    vector<ll> cnt = count_occurrences(ac, text, (int)pats.size());
    cout << "Counts in '" << text << "':";
    for (ll x : cnt) cout << " " << x;
    cout << "\n";
    cout << "Weighted sum: " << count_weighted(ac, text) << "\n";

    vector<vector<int>> pos = ac.get_match_indices(text, (int)pats.size());
    cout << "Matches for pat[0] ('he'):";
    for (int p : pos[0]) cout << " " << p;
    cout << "\n";
    return 0;
}