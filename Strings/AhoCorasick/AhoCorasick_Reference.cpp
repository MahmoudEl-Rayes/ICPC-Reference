// ==========================================================================
// AHO-CORASICK AUTOMATON -- PRINT-READY TACTICAL REFERENCE & SNIPPETS
// ==========================================================================
// SECTIONS:
//  [1] CORE_DFA    : Dense DFA (Merged `next` vs Separate `next`+`go`),
//                    Memory Traps, Alphabets, Euler Tour, Critical Pitfalls
//  [2] MATCH_FREQ  : rev_bfs Counts, Weighted Sum, Existence (O(|T|+V)),
//                    First/Last Occ, Distinct Positions + Window (CF 963D)
//  [3] FAIL_TREE   : Bottom-Up vs Top-Down DP (Exciting Menus), Longest
//                    Substring Chain, Euler Tour Duality (CF 163E),
//                    Heavy-Light Sqrt on Pattern Lengths (CF 547E)
//  [4] ONLINE_AC   : Offline Euler Tour vs Online Logarithmic Rebuilding
//  [5] DP_MODELS   : Rolling Array + Packed Backtracking, Prob/EV, Censoring
//                    & Min-Deletion, Digit DP, Leet-Speak, Matrix Expo (L<=1e18)
//  [6] GRAPH_APPS  : Shortest Superstring BFS, Lex Smallest Len-L >=K DFS
//  [7] GRID_8DIR   : 2D Grid 8-Direction Multi-Pattern Search
//  [8] TRAPS_CHECK : Onsite Bugs & Memory Checklist
//
// COMPLEXITIES (V <= 1 + sum(|P_i|), A = alpha):
//  - add(s): O(|s|)  | build(): O(V * A)  | advance(u, c): O(1)
//  - count_occ / first_pos / existence: O(|T| + V)
//  - count_weighted: O(|T|)  | Euler Tour: O(V)
//  - get_match_indices: O(|T| + matches) [Worst O(|T|*sqrt(sum|P|)) distinct,
//                       O(|T| * P) if duplicate patterns exist -> TLE!]
// ==========================================================================


// ==========================================================================
// [1] CORE AHO-CORASICK AUTOMATON (SMALL ALPHABET DETERMINISTIC DFA)
// ==========================================================================
// WHEN TO USE:
//  - Dense DFA when V * alpha <= 2e7 (<= 1e7 if `#define int long long`).
//    Otherwise (large/int/Unicode alphabet) -> use Large-Alphabet AC (map).
//
// MEMORY TRICK -- MERGING `next[]` & `go[]` (HALVES RAM!):
//  - With BOTH `next[26]` and `go[26]`: ~230 B/node (V=5e5 -> ~115 MB).
//  - MERGED into ONE `next[26]` (default below): ~115 B/node (V=1e6 fits in
//    256 MB! Drop unused `out`, `adj`, `st`, `en` for ~112 MB total).
//  - ALSO: keep indices/lengths as 32-bit `int` (NOT `#define int ll`); use
//    `ll` ONLY for `val` / `freq` / `ans`.
//  - CRITICAL TRAP (WHEN NOT TO MERGE `next` & `go`):
//    `build()` overwrites empty `next[u][c]` with virtual failure shortcuts,
//    creating cycles! If you MUST DFS the ORIGINAL Trie edges AFTER `build()`
//    (e.g., Trie+SAM DFS, or `getans` on Trie), KEEP `next[]` and `go[]`
//    separate (or mark `is_trie_edge` / store `dep[v] == dep[u] + 1`).
//
// ALPHABET MAPPINGS (`alpha` & `get_id`):
//  - 'a'..'z'            : alpha = 26,  c - 'a'
//  - '0'..'9'            : alpha = 10,  c - '0'
//  - 'a'..'z' + 'A'..'Z' : alpha = 52,  islower(c) ? c-'a' : c-'A'+26
//  - Alphanumeric        : alpha = 62,  isdigit? c-'0'+52 : ...
//  - Full ASCII          : alpha = 256, (unsigned char)c   // CAST!
//  - Leet-speak (SWERC)  : alpha = 36,  map 0->o,1->i,3->e,5->s,7->t, A->a

struct AhoCorasick {
    static const int A = 26; // UPDATE alphabet size

    inline int get_id(char c) const { return c - 'a'; } // UPDATE mapping

    struct Node {
        int next[A];        // Merged Trie + DFA transitions (see trap above)
        int link = 0;       // Longest strict suffix present in Trie
        int out_link = 0;   // Nearest strict ancestor that is an exact pattern
        int len = 0;        // Depth in Trie (exact length of pattern ending here)
        bool is_end = false;// Poisoned state: true iff any suffix is a pattern
        long long val = 0;  // Sum of weights/counts of all suffix patterns
        int match_mask = 0; // Bitmask of matched patterns (when m <= 20)
        int match_cnt = 0;  // Total count of matched patterns ending here
        vector<int> out;    // Pattern IDs ending EXACTLY here (int=-1 if distinct)

        Node() { memset(next, 0, sizeof next); }
    };

    vector<Node> t;
    vector<int> rev_bfs;    // Topological order (reverse for bottom-up!)
    vector<int> end_node;   // end_node[pat_idx] = terminal Trie node
    vector<vector<int>> adj;// Failure Tree adjacency list (rooted at 0)
    vector<int> st, en;     // 0-based HALF-OPEN Euler Tour [st[u], en[u])
    int timer = 0;

    AhoCorasick() { t.emplace_back(); }

    void clear() {
        t.clear(); t.emplace_back();
        rev_bfs.clear(); end_node.clear(); adj.clear();
    }

    int add(const string &s, int pat_idx = -1, long long w = 1) {
        if (s.empty()) return 0; // Guard: empty "" would poison root 0!
        int u = 0;
        for (char ch : s) {
            int c = get_id(ch);
            if (!t[u].next[c]) {
                int nxt = (int)t.size();
                t[u].next[c] = nxt;
                t.emplace_back();
                t[nxt].len = t[u].len + 1;
            }
            u = t[u].next[c];
        }
        t[u].is_end = true;
        t[u].val += w;
        t[u].match_cnt++;
        if (pat_idx >= 0) {
            if (pat_idx < 30) t[u].match_mask |= (1 << pat_idx);
            t[u].out.push_back(pat_idx);
            if (pat_idx >= (int)end_node.size()) end_node.resize(pat_idx + 1, 0);
            end_node[pat_idx] = u;
        }
        return u;
    }

    void build() {
        int sz = (int)t.size();
        adj.assign(sz, {});
        rev_bfs.clear();
        rev_bfs.reserve(sz);
        queue<int> q;
        q.push(0);

        while (!q.empty()) {
            int u = q.front(); q.pop();
            rev_bfs.push_back(u);
            for (int c = 0; c < A; ++c) {
                int v = t[u].next[c];
                if (v) {
                    // 1. Failure link FIRST (NEVER propagate before this!)
                    int f = u ? t[t[u].link].next[c] : 0;
                    t[v].link = f;
                    adj[f].push_back(v);

                    // 2. Top-Down propagations from failure ancestor `f`:
                    t[v].is_end |= t[f].is_end;          // State Poisoning
                    t[v].val += t[f].val;                // Weighted Sum
                    t[v].match_mask |= t[f].match_mask;  // Bitmask (App 3)
                    t[v].match_cnt += t[f].match_cnt;    // Count (App 4)
                    t[v].out_link = !t[f].out.empty() ? f : t[f].out_link;

                    q.push(v);
                } else {
                    // Virtual DFA transition (NOTE: overwrites next[u][c]!)
                    t[u].next[c] = u ? t[t[u].link].next[c] : 0;
                }
            }
        }
    }

    inline int advance(int u, char c) const { return t[u].next[get_id(c)]; }

    // Failure Tree Euler Tour: subtree of u is [st[u], en[u] - 1]
    // (For 1-based BIT, pass st[u] + 1 and en[u]).
    void build_euler_tour() {
        st.assign(t.size(), 0);
        en.assign(t.size(), 0);
        timer = 0;
        dfs_euler(0);
    }
    void dfs_euler(int u) {
        st[u] = timer++;
        for (int v : adj[u]) dfs_euler(v);
        en[u] = timer;
    }
};


// ==========================================================================
// [2] MATCHING, FREQUENCY, EXISTENCE & POSITIONS
// ==========================================================================

// [2A] Exact Occurrence Count of Every Pattern -- O(|T| + V) via rev_bfs
// ALWAYS use this instead of jumping `out_link` for counts!
vector<long long> count_occurrences(const AhoCorasick &ac,
                                    const string &text, int m) {
    vector<long long> freq(ac.t.size(), 0);
    int u = 0;
    for (char c : text) { u = ac.advance(u, c); freq[u]++; }
    for (int i = (int)ac.rev_bfs.size() - 1; i >= 1; --i) {
        int node = ac.rev_bfs[i];
        freq[ac.t[node].link] += freq[node];
    }
    vector<long long> ans(m, 0);
    for (int node = 1; node < (int)ac.t.size(); ++node)
        for (int id : ac.t[node].out) ans[id] = freq[node];
    return ans;
}

// [2B] Total Weighted Sum of All Pattern Occurrences -- O(|T|)
long long count_weighted(const AhoCorasick &ac, const string &text) {
    long long total = 0;
    int u = 0;
    for (char c : text) { u = ac.advance(u, c); total += ac.t[u].val; }
    return total;
}

// [2C] Fast Existence Check (YES/NO) -- O(|T| + V) via `visited` + `out_link`
// Each node is climbed AT MOST ONCE across the entire text (no rev_bfs needed).
vector<bool> check_existence(const AhoCorasick &ac, const string &text, int m) {
    vector<char> vis(ac.t.size(), 0);
    vector<bool> found(m, false);
    int u = 0;
    for (char c : text) {
        u = ac.advance(u, c);
        for (int tmp = u; tmp && !vis[tmp]; tmp = ac.t[tmp].out_link) {
            vis[tmp] = 1;
            for (int id : ac.t[tmp].out) found[id] = true;
        }
    }
    return found;
}

// [2D] First (or Last) Occurrence Start Index -- O(|T| + V) via rev_bfs
// Replace `min` with `max` (init -1) for LAST occurrence!
vector<int> first_occurrence(const AhoCorasick &ac, const string &text, int m) {
    const int INF_POS = 1e9;
    vector<int> mn(ac.t.size(), INF_POS);
    int u = 0;
    for (int i = 0; i < (int)text.size(); ++i) {
        u = ac.advance(u, text[i]);
        mn[u] = min(mn[u], i); // stores 0-based END index
    }
    for (int i = (int)ac.rev_bfs.size() - 1; i >= 1; --i) {
        int node = ac.rev_bfs[i], f = ac.t[node].link;
        mn[f] = min(mn[f], mn[node]);
    }
    vector<int> ans(m, -1);
    for (int node = 1; node < (int)ac.t.size(); ++node)
        if (mn[node] < INF_POS)
            for (int id : ac.t[node].out)
                ans[id] = mn[node] - ac.t[node].len + 1; // 0-based START
    return ans;
}

// [2E] All Match Indices (ONLY if positions needed) & Shortest k-Occ Window
// (CF 963D Frequency of String):
// Safe when patterns are DISTINCT (total matches <= |T| * sqrt(sum |P|)).
vector<vector<int>> get_match_indices(const AhoCorasick &ac,
                                      const string &text, int m) {
    vector<vector<int>> res(m);
    int u = 0;
    for (int i = 0; i < (int)text.size(); ++i) {
        u = ac.advance(u, text[i]);
        for (int tmp = u; tmp > 0; tmp = ac.t[tmp].out_link)
            for (int id : ac.t[tmp].out)
                res[id].push_back(i - ac.t[tmp].len + 1); // 0-based start
    }
    return res;
}
// Shortest substring containing pattern i at least k[i] times (using `res`):
//   if ((int)res[i].size() >= k[i])
//     for (int j = k[i] - 1; j < (int)res[i].size(); ++j)
//       best[i] = min(best[i], pat_len[i] + res[i][j] - res[i][j - k[i] + 1]);


// ==========================================================================
// [3] FAIL TREE DP, SUBSTRING CHAINS, EULER TOUR DUALITY & SQRT HEAVY-LIGHT
// ==========================================================================

// [3A] DUAL FAIL-TREE PROPAGATION (Exciting Menus: max pref_cnt * |sub| * A)
// Remember: `v = link[u]` is a SHORTER SUFFIX of `u` (ancestor in Fail Tree).
//   - BOTTOM-UP (rev_bfs, child -> link): pushes data from LONGER strings u
//     up to their shorter suffix v = link[u].
//     Example (Exciting Menus): during add(S_i, A_i), at every Trie prefix
//     node `cur` do `cnt[cur]++`, `mxA[cur] = max(mxA[cur], A_i[j])`.
//     After build(), iterate `rev_bfs` backward:
//       `mxA[link[u]] = max(mxA[link[u]], mxA[u]);`
//     Answer = `max_u(1LL * len[u] * cnt[u] * mxA[u])`! (No re-walk needed!)
//   - TOP-DOWN (inside build() BFS, link -> child): pushes data from SHORTER
//     suffixes f = link[v] down to longer node v.
//     Example (Exciting Menus): `best[v] = max(cnt[v] * len[v], best[f])`.
//     Walk each string S_i: at prefix node u (pos j),
//     `ans = max(ans, best[u] * A_i[j])`. (Watch negative A_i: track min too!)
//   - NOTE: `rev_bfs` reverse order ALWAYS gives valid bottom-up order in
//     O(V) (faster than sorting nodes by `len` descending which is O(V log V)).

// [3B] LONGEST SUBSTRING CHAIN (UVa Growing Strings) -- O(V * A) INSIDE BFS!
// Problem: largest subset of patterns where each is a substring of the next.
// Idea: Both Trie parent `u` (len-1) and Fail parent `f = link[v]` (< len)
//       are ALREADY processed before `v` in BFS order!
// Inside build() when `v = t[u].next[c]` exists:
//   t[v].chain = max(t[u].chain, t[f].chain) + (t[v].is_exact_end ? 1 : 0);
//   best_chain = max(best_chain, t[v].chain);
// (Use `is_exact_end` BEFORE poisoning `is_end`, NOT poisoned `is_end`!)

// [3C] FAIL TREE EULER TOUR DUALITY (Static AC + Dynamic/Range Queries):
//   - MODE 1 (CF 163E e-Government -- Toggle patterns +i/-i, Query text ?s):
//       * Toggle pattern i ON (+1) / OFF (-1): guard with `stat[i]`, then
//         BIT/SegTree Range Add `+1/-1` on `[st[end_node[i]], en[end_node[i]])`.
//       * Query text `s`: walk `u = advance(u, c)`, sum Point Query `bit(st[u])`.
//   - MODE 2 (Text updates, Pattern range query):
//       * Walk text `s`: Point Add `+1` at `st[u]` for every prefix `u` of `s`.
//       * Query pattern `p`: Range Sum over subtree `[st[p], en[p] - 1]`.

// [3D] HEAVY-LIGHT (SQRT) ON PATTERN LENGTHS (CF 547E -- Mike and Friends):
// Problem: Given n strings s[0..n-1] (sum |s| = M) and q queries (l, r, k):
//          count total occurrences of s[l..r] inside s[k] (or vice versa!).
// Let SQ = sqrt(M) (~320 for M = 1e5).
//   1. LIGHT (`|s[k]| < SQ`): split query (l, r, k) into `+1` at `r` and `-1`
//      at `l - 1`. Sweep i = 0..n-1:
//        - Range Add `+1` on Fail Tree subtree `[st[pos[i]], en[pos[i]] - 1]`.
//        - For each event `(k, qid, sgn)` at `i`: walk `s[k]`, sum
//          `bit.point_query(st[u])`, add `sgn * cur` to `ans[qid]`.
//      Cost: O(q * SQ * log V).
//   2. HEAVY (`|s[k]| >= SQ`): at most M / SQ distinct heavy strings!
//      For each unique heavy `k`:
//        - Walk `s[k]`, `cnt[u]++`; push `cnt` UP Fail Tree via `rev_bfs`.
//        - Build prefix sum `pref[j+1] = pref[j] + cnt[pos[j]]` (j=0..n-1).
//        - Answer every query `(l, r, k)` in O(1): `pref[r + 1] - pref[l]`.
//      Cost: O((M / SQ) * (V + n)) = O(M * sqrt(M)).
// (Flip roles if query asks occurrences of s[k] inside s[l..r]: sweep adds
//  +1 at all prefixes of s[i] via Point Add, light queries Range Sum on
//  s[k]'s subtree; heavy walks all texts or marks s[k]'s subtree!)


// ==========================================================================
// [4] OFFLINE VS ONLINE DYNAMIC AC (LOGARITHMIC REBUILDING)
// ==========================================================================
// Standard AC is STATIC (rebuild = O(sum |P|)).
//  - OFFLINE: Insert all patterns upfront, use Fail Tree Euler Tour + BIT
//    to toggle patterns ON/OFF in O(log V) (Mode 1 in [3C]).
//  - ONLINE FORCED (CF 710F String Set Queries):
//    Maintain O(log Q) active ACs of sizes 2^0, 2^1, ... (binary addition!).
//    * Insert(s): make bucket of size 1; while last two buckets have equal
//      size, merge their string lists and rebuild one AC.
//      Amortized insert: O(|s| * log Q).
//    * Query(T): sum `count_weighted(ac_b, T)` across all O(log Q) buckets!
//      Query time: O(|T| * log Q).
//    * Online Delete(s): keep TWO `DynamicAho` instances (`added` & `deleted`),
//      answer = `added.query(T) - deleted.query(T)`!

struct DynamicAho {
    vector<vector<string>> strs;
    vector<AhoCorasick> acs;

    void insert(const string &s) {
        vector<string> cur = {s};
        while (!strs.empty() && strs.back().size() == cur.size()) {
            cur.insert(cur.end(), strs.back().begin(), strs.back().end());
            strs.pop_back();
            acs.pop_back();
        }
        AhoCorasick ac;
        for (int i = 0; i < (int)cur.size(); ++i) ac.add(cur[i], i, 1);
        ac.build();
        strs.push_back(move(cur));
        acs.push_back(move(ac));
    }

    long long query(const string &text) const {
        long long res = 0;
        for (const auto &ac : acs) res += count_weighted(ac, text);
        return res;
    }
};


// ==========================================================================
// [5] DYNAMIC PROGRAMMING MODELS ON AHO-CORASICK
// ==========================================================================

// [5A] Memory-Optimized String Avoidance DP + Backtracking (Rolling Array)
// Fixes 8 GB MLE on [10005][100005]:
//  - `dp[2][V]` rolling array drops cost table to ~1.6 MB.
//  - `unsigned short prv_st` (valid for V < 65536) + `char prv_ch` packs
//    backtracking history into 3 bytes/state!
const int MAX_L = 10005, MAX_V = 65005;
const long long INF_DP = 1e18;
long long dp_roll[2][MAX_V];
unsigned short prv_st[MAX_L][MAX_V];
char prv_ch[MAX_L][MAX_V];

string solve_min_cost_avoid(const AhoCorasick &ac, int L,
                            const vector<long long> &char_cost) {
    int V = (int)ac.t.size();
    fill(dp_roll[0], dp_roll[0] + V, INF_DP);
    dp_roll[0][0] = 0;

    for (int i = 1; i <= L; ++i) {
        int cur = i & 1, prv = cur ^ 1;
        fill(dp_roll[cur], dp_roll[cur] + V, INF_DP);
        for (int u = 0; u < V; ++u) {
            if (dp_roll[prv][u] == INF_DP) continue;
            for (int c = 0; c < 26; ++c) {
                int v = ac.t[u].next[c];
                if (ac.t[v].is_end) continue; // Poisoned state blocked!
                long long nc = dp_roll[prv][u] + char_cost[c];
                if (nc < dp_roll[cur][v]) {
                    dp_roll[cur][v] = nc;
                    prv_st[i][v] = (unsigned short)u;
                    prv_ch[i][v] = (char)('a' + c);
                }
            }
        }
    }
    int best_u = -1;
    long long best = INF_DP;
    for (int u = 0; u < V; ++u)
        if (dp_roll[L & 1][u] < best) best = dp_roll[L & 1][u], best_u = u;
    if (best_u == -1) return "IMPOSSIBLE";

    string ans;
    for (int i = L; i >= 1; --i) {
        ans += prv_ch[i][best_u];
        best_u = prv_st[i][best_u];
    }
    reverse(ans.begin(), ans.end());
    return ans;
}

// [5B] CLASSIC DP VARIANTS (STATE & TRANSITION RECIPES):
//  1. Probability / EV Avoidance (UVa 11468, alpha=62, multi-test vis_id):
//       if (ac.t[u].is_end) return 0.0;
//       if (idx == L) return 1.0;
//       if (vis[idx][u] == tc_id) return memo[idx][u]; // O(1) multi-test!
//       vis[idx][u] = tc_id; double ret = 0;
//       for (char c : active_chars) ret += f(idx+1, ac.advance(u,c)) * pr[c];
//
//  2. Min Replacements / Censoring (alpha=256, replace char with safe ' '):
//       if (ac.t[u].is_end) return INF;
//       if (idx == len) return 0;
//       keep = f(idx + 1, ac.advance(u, line[idx]));
//       repl = 1 + f(idx + 1, ac.advance(u, ' ')); // or any safe char
//       return min(keep, repl);
//
//  3. Min Deletions to Avoid Forbidden Patterns (CF 1400F):
//       keep = f(idx + 1, ac.advance(u, s[idx]));
//       del  = 1 + f(idx + 1, u); // stay at same AC state u!
//       return min(keep, del);
//
//  4. Digit DP on Aho-Corasick (CF 585F, alpha=10, range [X, Y]):
//       State: dp[idx][tight_l][tight_r][u][matched]
//       Base: if (idx == d) return matched;
//       Loop d = (tl ? X[i]-'0' : 0) .. (tr ? Y[i]-'0' : 9):
//         nxt = ac.t[u].next[d];
//         add f(idx+1, tl && d==lo, tr && d==hi, nxt, matched | ac.t[nxt].is_end)
//
//  5. Password / Custom Alphabet DP (SWERC):
//       Fold equivalent chars inside `get_id(c)` (e.g. '0'->'o', 'A'->'a').
//       State: dp[idx][u][stopped][has_up][has_lo][has_dig]; allow stopping
//       once `idx >= min_len` (`stopped = 1` freezes further char transitions).
//
//  6. MATRIX EXPONENTIATION ON AC DFA (Huge Length L <= 1e18, V <= 150):
//       - Count strings of length L avoiding forbidden patterns:
//           Build V x V matrix M: for each non-poisoned u and char c, if
//           !t[v].is_end then M[u][v] += 1. Answer = sum_v (M^L)[0][v].
//       - Max total weight of length-L string (CF 696D Legen...):
//           Build (max, +) matrix M (init -INF): for each u, c with
//           v = t[u].next[c], set M[u][v] = max(M[u][v], t[v].val).
//           Raise M^L using (max, +) matmul in O(V^3 log L);
//           Answer = max_v (M^L)[0][v].


// ==========================================================================
// [6] GRAPH SEARCH APPS ON AC (SUPERSTRING BFS & LEX-SMALLEST DFS)
// ==========================================================================

// [6A] Shortest String Containing All m Patterns (m <= 20) -- BFS on [u][mask]
// Iterating c = 'a'..'z' AUTOMATICALLY yields the LEXICOGRAPHICALLY SMALLEST
// among all shortest superstrings!
string find_shortest_superstring(const AhoCorasick &ac, int m) {
    int target = (1 << m) - 1, V = (int)ac.t.size();
    struct Par { int pu, pm; char c; };
    vector<vector<int>> dist(V, vector<int>(1 << m, 1e9));
    vector<vector<Par>> par(V, vector<Par>(1 << m, {-1, -1, 0}));
    queue<pair<int, int>> q;
    q.push({0, 0}); dist[0][0] = 0;

    int fu = -1, fm = -1;
    while (!q.empty()) {
        auto [u, mask] = q.front(); q.pop();
        if (mask == target) { fu = u; fm = mask; break; }
        for (int c = 0; c < 26; ++c) {
            int v = ac.t[u].next[c];
            int nm = mask | ac.t[v].match_mask;
            if (dist[u][mask] + 1 < dist[v][nm]) {
                dist[v][nm] = dist[u][mask] + 1;
                par[v][nm] = {u, mask, (char)('a' + c)};
                q.push({v, nm});
            }
        }
    }
    if (fu == -1) return "IMPOSSIBLE";
    string ans;
    while (fu != 0 || fm != 0) {
        auto [pu, pm, ch] = par[fu][fm];
        ans += ch; fu = pu; fm = pm;
    }
    reverse(ans.begin(), ans.end());
    return ans;
}

// [6B] Lexicographically Smallest String of Length L with >= K Matches -- DFS
// First valid path found iterating 'a'..'z' is guaranteed lex-smallest.
// MEMORY WARNING: 3D `failed[V][L+1][K+1]` exceeds 256 MB if V*L*K > 2e8!
// Fix when large: precompute 2D `max_match[rem_len][u]` via DP (max matches
// achievable from state u in `rem_len` steps), then greedily pick smallest
// char `c` where `cur_cnt + t[v].match_cnt + max_match[L-1-i][v] >= K`!
bool dfs_lex(int u, int len, int cnt, int L, int K, string &cur,
             const AhoCorasick &ac, vector<vector<vector<char>>> &failed) {
    if (len == L) return cnt >= K;
    int bc = min(cnt, K);
    if (failed[u][len][bc]) return false;
    for (int c = 0; c < 26; ++c) {
        int v = ac.t[u].next[c];
        cur += (char)('a' + c);
        if (dfs_lex(v, len + 1, cnt + ac.t[v].match_cnt, L, K, cur, ac, failed))
            return true;
        cur.pop_back();
    }
    failed[u][len][bc] = 1;
    return false;
}


// ==========================================================================
// [7] 2D GRID 8-DIRECTION MULTI-PATTERN SEARCH (UVa Word Puzzles)
// ==========================================================================
// Walk each ray ONCE by starting ONLY from cells whose predecessor
// `(r - dx[d], c - dy[d])` is out of bounds. Total work: O(8 * R * C + occ).
const int DX8[8] = {-1, -1, 0, 1, 1, 1, 0, -1};
const int DY8[8] = { 0,  1, 1, 1, 0,-1,-1, -1};

void search_grid_8dir(const AhoCorasick &ac, const vector<string> &g,
                      int R, int C, vector<array<int, 3>> &found) {
    for (int d = 0; d < 8; ++d) {
        for (int r = 0; r < R; ++r) {
            for (int c = 0; c < C; ++c) {
                int pr = r - DX8[d], pc = c - DY8[d];
                if (pr >= 0 && pr < R && pc >= 0 && pc < C) continue;
                int u = 0, x = r, y = c;
                while (x >= 0 && x < R && y >= 0 && y < C) {
                    u = ac.advance(u, g[x][y]);
                    for (int tmp = u; tmp; tmp = ac.t[tmp].out_link) {
                        int L = ac.t[tmp].len;
                        for (int id : ac.t[tmp].out)
                            found[id] = {x - DX8[d] * (L - 1),
                                         y - DY8[d] * (L - 1), d};
                    }
                    x += DX8[d]; y += DY8[d];
                }
            }
        }
    }
}


// ==========================================================================
// [8] ONSITE TRAPS & CHECKLIST
// ==========================================================================
// 1. LINK BEFORE PROPAGATE: NEVER do `t[v].is_end |= t[t[u].link].is_end`
//    before setting `t[v].link`! ALWAYS compute `f = t[v].link` FIRST, then
//    propagate from `t[f]` (`is_end`, `val`, `out_link`, `match_mask/cnt`).
// 2. FORGOT `ac.build()`: silently gives WA (all links & transitions stay 0).
// 3. EMPTY PATTERN `""`: `add("")` poisons root 0 and breaks every DP/search.
// 4. MERGED `next[]` TRAP: After `build()`, `next[u][c]` contains virtual
//    failure shortcuts (cycles!). Keep `next[]` and `go[]` separate if you
//    need to DFS original Trie edges post-build.
// 5. SIGNED CHAR WITH `alpha = 256`: Always cast `(unsigned char)c`.
// 6. `out_link` TLE TRAP: Jumping `out_link` is O(|T|*sqrt(sum|P|)) ONLY if
//    patterns are distinct; duplicates degrade to O(|T|*P). Use `rev_bfs`
//    for counts / min / max, and `visited` guard for YES/NO existence.
// 7. MEMORY (`#define int ll`): Keep AC transition tables `int` (4B), NOT
//    `long long` (8B); 1e6 * 26 * 8B = 208 MB alone -> MLE!
// 8. DUPLICATE PATTERNS: Share the same `end_node[pat_idx]`; store all IDs
//    in `t[u].out` and accumulate `t[u].val += w` (NOT `= w`).
// 9. EULER TOUR BOUNDS: `[st[u], en[u])` is 0-based HALF-OPEN; inclusive
//    subtree is `[st[u], en[u] - 1]`. For 1-based BIT pass `st[u]+1, en[u]`.