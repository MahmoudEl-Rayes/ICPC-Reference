// ============================================================================
// Aho-Corasick Automaton (Large Alphabet / Integer Sequences) - Standalone
// ============================================================================
// When to use:
//   - Use Small Alphabet (dense arrays) only when V * ALPHA <= 2e7
//     (<= 1e7 if using `#define int long long`), where V <= 1 + sum(|P_i|).
//   - Otherwise (large ALPHA, Unicode, or integer arrays up to 1e9), use this
//     sparse `map<int, int>` version to avoid MLE (memory is strict O(V)).
//
// Complexities (V <= 1 + sum(|P_i|), deg <= alphabet size):
//   - add(s, pattern_idx, w):  O(|s| * log(deg))
//   - build():                 O(V * log(deg))
//   - build_euler_tour():      O(V)
//   - advance(u, c):           O(log(deg)) amortized ONLY on a linear text walk
//   - count_occurrences():     O(|T| * log(deg) + V) via Reverse BFS
//   - count_weighted():        O(|T| * log(deg)) via BFS-propagated `val`
//   - get_match_indices():     O(|T| * log(deg) + matches)
// Space Complexity:            O(V)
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
//   AhoCorasickLarge ac;
//   for (int i = 0; i < m; i++) ac.add(pat[i], i); // accepts vector<int> or string
//   ac.build();
//   vector<ll> cnt = count_occurrences(ac, text, m);
//   ll total_w = count_weighted(ac, text);
//   ac.build_euler_tour(); // subtree of pattern i: [ac.st[p], ac.en[p] - 1]
//                          // where p = ac.end_node[i]
//
// Critical Traps:
//   - `advance(u, c)` is amortized ONLY on a sequential left-to-right text walk.
//     Calling it repeatedly from the same DP state breaks amortization to
//     O(depth * log(deg)) per call.
//   - Empty patterns "" / {} are ignored by `add()` (prevents poisoning root 0);
//     handle empty patterns separately if the problem allows them.
//   - Multi-testcase: construct a fresh `AhoCorasickLarge ac;` per test case.
// ============================================================================

// Problem: Multi-pattern matching, weighted counts, and Failure Tree queries
//          over large / arbitrary integer or full-byte alphabets.
// Idea: Replace dense `next[alpha]`/`go[alpha]` arrays with sparse
//       `map<int, int> next`, resolving missing edges by walking `link` in
//       `advance()`. Keeps strict O(V) memory regardless of alphabet size.
// Traps: `advance()` is amortized O(log deg) only on linear text walks (not
//        repeated branching DP queries from one state). Empty patterns ignored.
// Complexity: Build O(V log deg), Walk O(|T| log deg), Space O(V).
struct AhoCorasickLarge {
    struct Node {
        map<int, int> next; // UPDATE: change key to ll if values > 2e9
        int link = 0;       // Longest strict suffix that exists in Trie
        int out_link = 0;   // Nearest strict ancestor that is an exact pattern match
        int len = 0;        // Depth in Trie (exact length of any pattern ending here)
        bool is_end = false;
        ll val = 0;         // UPDATE: total weight/count of all suffix patterns (BFS-propagated)
        vector<int> out;    // IDs of patterns that exactly end at this node
    };

    vector<Node> t;
    vector<int> rev_bfs;    // Reverse topological order for Fail Tree propagation
    vector<int> end_node;   // end_node[pattern_idx] = terminal Trie node

    // Euler Tour for Failure Tree subtree queries: [st[u], en[u] - 1]
    vector<vector<int>> adj;
    vector<int> st, en;
    int timer = 0;

    AhoCorasickLarge() {
        t.emplace_back(); // Root node at index 0
    }

    // Accepts vector<int> for large integer alphabets
    void add(const vector<int> &s, int pattern_idx, ll w = 1) {
        if (s.empty()) return;
        int cur = 0;
        for (int ch : s) {
            if (!t[cur].next.count(ch)) {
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

    // Overload for standard strings (signed/unsigned chars map cleanly into int keys)
    void add(const string &s, int pattern_idx, ll w = 1) {
        vector<int> vec(s.begin(), s.end());
        add(vec, pattern_idx, w);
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

            for (auto &[c, v] : t[u].next) {
                if (u == 0) {
                    t[v].link = 0;
                } else {
                    int f = t[u].link;
                    while (f > 0 && !t[f].next.count(c)) {
                        f = t[f].link;
                    }
                    auto it = t[f].next.find(c);
                    t[v].link = (it != t[f].next.end()) ? it->second : 0;
                }

                adj[t[v].link].push_back(v);
                t[v].is_end |= t[t[v].link].is_end;
                t[v].val += t[t[v].link].val;
                t[v].out_link = !t[t[v].link].out.empty() ? t[v].link : t[t[v].link].out_link;

                q.push(v);
            }
        }
    }

    inline int advance(int u, int c) const {
        while (u > 0 && !t[u].next.count(c)) {
            u = t[u].link;
        }
        auto it = t[u].next.find(c);
        if (it != t[u].next.end()) {
            u = it->second;
        }
        return u;
    }

    // Returns 0-based starting indices of all matches (only use if positions are needed!)
    vector<vector<int>> get_match_indices(const vector<int> &text, int num_patterns) const {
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
// Idea: Walk `text` accumulating hits in `freq[u]`, then push counts up the
//       Failure Tree along `link` in `rev_bfs` order without `out_link` loops.
// Traps: Requires `ac.build()` beforehand. Duplicate patterns share a terminal
//        node and all receive the same count via `t[node].out`.
// Complexity: Time O(|text| * log(deg) + V), Space O(V + num_patterns).
vector<ll> count_occurrences(const AhoCorasickLarge &ac, const vector<int> &text, int num_patterns) {
    vector<ll> freq(ac.t.size(), 0);
    int u = 0;
    for (int c : text) {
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
// Idea: Walk `text` summing BFS-propagated `ac.t[u].val` at each visited state.
// Traps: Requires `ac.build()` beforehand; uses `ll` to avoid 32-bit overflow.
// Complexity: Time O(|text| * log(deg)), Space O(1) auxiliary.
ll count_weighted(const AhoCorasickLarge &ac, const vector<int> &text) {
    ll total = 0;
    int u = 0;
    for (int c : text) {
        u = ac.advance(u, c);
        total += ac.t[u].val;
    }
    return total;
}

int main() {
    AhoCorasickLarge ac;
    vector<vector<int>> pats = {{-1000000000, 5}, {5, 1000000000}, {-1000000000, 5}};
    for (int i = 0; i < (int)pats.size(); i++) {
        ac.add(pats[i], i, i + 1);
    }
    ac.build();
    ac.build_euler_tour();

    vector<int> text = {-1000000000, 5, 1000000000, -1000000000, 5};
    vector<ll> cnt = count_occurrences(ac, text, (int)pats.size());
    cout << "Counts:";
    for (ll x : cnt) cout << " " << x;
    cout << "\n";
    cout << "Weighted sum: " << count_weighted(ac, text) << "\n";
    return 0;
}
