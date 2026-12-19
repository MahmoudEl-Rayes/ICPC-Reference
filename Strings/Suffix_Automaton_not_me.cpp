// ============================================================================
// Suffix Automaton (SAM) - Exhaustive Reference & Manipulation Encyclopedia
// ============================================================================
// Contents:
//   - Section 1: Exhaustive SAM Manipulation & Contest Recipes
//       1. Core Structure, endpos Invariants, Clones vs Non-Clones
//       2. Alphabet Tradeoff (array[26] vs map)
//       3. Substring LCS & Range Query on t[l..r] inside s (RMQ + Binary Search)
//       4. Cyclic Shifts Occurrence Count (CF 235C - Cyclical Quest)
//       5. Distinct Substrings with Prefix st and Suffix en
//       6. Start / End Constrained & Non-Overlapping Repeated Substrings
//       7. K-th Lexicographical Substring (Distinct & Non-Distinct)
//       8. Suffix Link Tree (Parent Tree): Lifting, DSU-on-Tree, SegTree Merging
//       9. Generalized SAM & Link-Tree Propagation for K-String LCS
//      10. Shortest Non-Appearing Substring (O(26 * N) BFS)
//   - Section 2: `struct SuffixAutomaton` (Full O(N) Lowercase Black Box:
//       extend, build_occurrences, mark_terminals, build_tree, build_lifting,
//       get_state, is_substring, get_frequency, count_distinct,
//       longest_repeating_len, longest_repeating_str, first_occurrence,
//       last_occurrence, is_suffix, lcs_array, get_lcs, get_lcs_of_k_strings,
//       count_cyclic_shifts, kth_substring, kth_substring_non_distinct,
//       get_all_occurrences, smallest_substring, largest_substring,
//       shortest_non_appearing, count_distinct_of_length,
//       get_state_for_substring, query_frequency)
//   - Section 3: `struct GenSAM` (Generalized SAM for Multiple Strings + K-LCS)
//
// ============================================================================
// SECTION 1: EXHAUSTIVE SAM MANIPULATION & CONTEST RECIPES
// ============================================================================
//
// 1. CORE STRUCTURE, ENDPOS INVARIANTS, CLONES VS NON-CLONES
//    - States = equivalence classes of substrings sharing the exact same
//      `endpos` set (set of 0-based ending indices in S).
//    - Size bounds: <= 2*N - 1 states (N >= 2), <= 3*N - 4 transitions (N >= 3).
//    - Each state `u > 0` represents all substrings ending at `endpos(u)` with
//      lengths in the half-open interval `(len[link[u]], len[u]]`:
//      * Distinct substrings in state `u` = `len[u] - len[link[u]]`.
//      * Total distinct non-empty substrings = `sum_{u=1..sz-1} (len[u] - len[link[u]])`.
//      * Sum of lengths of all distinct substrings:
//          for `u > 0`, `L = len[link[u]] + 1`, `R = len[u]`:
//          add `(R - L + 1) * (L + R) / 2`.
//    - Non-clones vs Clones:
//      * Real state `cur`: created for prefix `S[0..i]`. Has `cnt[cur] = 1`,
//        `is_clone[cur] = 0`, `firstpos[cur] = lastpos[cur] = len[cur] - 1`.
//      * Clone state `clone`: splits state `q` when `len[p] + 1 < len[q]`.
//        Adds NO new ending position! MUST set `cnt[clone] = 0`,
//        `is_clone[clone] = 1`, `firstpos[clone] = firstpos[q]`,
//        `lastpos[clone] = -1`.
//      * Propagate bottom-up in suffix-link tree (decreasing `len[u]` via O(N)
//        counting sort): `cnt[link[u]] += cnt[u]`,
//        `lastpos[link[u]] = max(lastpos[link[u]], lastpos[u])`.
//    - Terminals: walk `p = last; while (p > 0) { is_terminal[p] = 1; p = link[p]; }`.
//      A substring P is a suffix of S iff its state `u` has `is_terminal[u] == 1`.
//
// 2. ALPHABET TRADEOFF
//    - `array<int, 26>` / `int nxt[26]`: O(N) build/query, ~20 MB per 2e5 states
//      (prefer for lowercase `'a'..'z'`, N up to 5e5-1e6).
//    - `map<char, int>` / `map<int, int>`: O(N log sigma), handles arbitrary
//      ASCII, integers, or huge alphabets (see `Suffix_Automaton.cpp`).
//    - Rule of thumb: `V * sigma <= 2e7` -> flat array; else `map`.
//
// 3. SUBSTRING LCS / RANGE QUERY ON t[l..r] INSIDE s (RMQ + BINARY SEARCH)
//    - Problem: Given string `s`, string `t`, and Q queries `(l, r)`, find the
//      longest substring of `t[l..r]` that occurs anywhere in `s`.
//    - Step 1: Build SAM on `s`.
//    - Step 2: Walk `t` on SAM(s) tracking `(u, len)`:
//        int u = 0, len = 0;
//        for (int idx = 0; idx < (int)t.size(); idx++) {
//            int c = t[idx] - 'a';
//            while (u != -1 && nxt[u][c] == -1) {
//                u = link[u];
//                len = (u == -1 ? 0 : len_arr[u]);
//            }
//            if (u == -1) { u = 0; len = 0; }
//            else { u = nxt[u][c]; len++; }
//            val[idx] = len; // longest suffix of t[0..idx] occurring in s
//        }
//    - Step 3: Build a Max RMQ Sparse Table on `val[0..|t|-1]`.
//    - Step 4: Answer query `(l, r)` in O(log |t|) by binary searching `mid`
//      in `[1, r - l + 1]`: a common substring of length `mid` fits inside
//      `t[l..r]` iff some endpoint `idx in [l + mid - 1, r]` has `val[idx] >= mid`:
//        int lo = 1, hi = r - l + 1, ans = 0;
//        while (lo <= hi) {
//            int mid = (lo + hi) / 2;
//            if (rmq_max(l + mid - 1, r) >= mid) { ans = mid; lo = mid + 1; }
//            else hi = mid - 1;
//        }
//    - Complexity: O(|s| + |t| log |t|) build, O(log |t|) per query.
//      (Global LCS(s, t) is simply `max_i val[i]` in O(|s| + |t|).)
//
// 4. CYCLIC SHIFTS OCCURRENCE COUNT (CF 235C - CYCLICAL QUEST)
//    - Problem: Given text `s` and queries `qq`, count total occurrences in `s`
//      of all DISTINCT cyclic shifts of `qq`.
//    - Step 1: Build SAM on `s` and run `build_occurrences()` for `cnt[]`.
//    - Step 2: For query `qq` of length `m = |qq|`, increment `id = ++vis_timer`
//      and walk `qq + qq` (first `2 * m - 1` characters) tracking `(u, len)`:
//        int u = 0, len = 0; ll ans = 0;
//        for (int i = 0; i < 2 * m - 1; i++) {
//            int c = qq[i < m ? i : i - m] - 'a';
//            while (u != -1 && nxt[u][c] == -1) {
//                u = link[u];
//                len = (u == -1 ? 0 : len_arr[u]);
//            }
//            if (u == -1) { u = 0; len = 0; }
//            else { u = nxt[u][c]; len++; }
//            if (len > m) {
//                len--;
//                if (len_arr[link[u]] == len) u = link[u];
//            }
//            if (len == m && vis[u] != id) {
//                vis[u] = id;
//                ans += cnt[u];
//            }
//        }
//    - Why the shrink check works: invariant is `len[link[u]] < len <= len[u]`.
//      Decreasing `len` by 1 only crosses out of state `u` when `len == len[link[u]]`,
//      in which case jumping `u = link[u]` restores the exact state!
//    - Stamping `vis[u] = id` prevents duplicate cyclic shifts (e.g. `"abab"`)
//      from double-counting the same state.
//    - Complexity: O(|qq|) per query.
//
// 5. DISTINCT SUBSTRINGS WITH PREFIX `st` AND SUFFIX `en`
//    - Problem: Given `s`, prefix `st`, and suffix `en`, count distinct
//      substrings of `s` starting with `st` and ending with `en` (length >= max(|st|, |en|)).
//    - Step 1: Precompute `is_st[i]` (1 iff `s[i..i+|st|-1] == st`) and
//      `is_en[j]` (1 iff `s[j-|en|+1..j] == en`) via KMP / Z / Hashing in O(|s|).
//    - Step 2: Build SAM on `s`.
//    - Step 3: Walk from every starting index `idx` where `is_st[idx] == 1`,
//      tracking `(u, len)` along `j = idx .. n - 1`:
//        // Approach A (Direct `(u, len)` marking, O(N^2) for N <= 2000-5000):
//        // Every distinct substring corresponds to a UNIQUE pair `(u, len)`.
//        int min_len = max((int)st.size(), (int)en.size());
//        // vis_len[u] stores already-counted lengths for state u (or 2D vis[u][len])
//        for (int idx = 0; idx < n; idx++) {
//            if (!is_st[idx]) continue;
//            int u = 0, len = 0;
//            for (int j = idx; j < n; j++) {
//                u = nxt[u][s[j] - 'a'];
//                len++;
//                if (len >= min_len && is_en[j] && !vis[u][len]) {
//                    vis[u][len] = 1;
//                    ans++;
//                }
//            }
//        }
//      * Memory-light state-level deduplication (avoids O(N^2) 2D array):
//        Since `s[idx..j]` ends at `j`, if `is_en[j] == 1` then EVERY occurrence
//        in `endpos(u)` ends with `en` (because `len >= |en|` and all strings in
//        `u` share the same suffix of length `|en|`). Thus instead of `vis[u][len]`,
//        you can either:
//        (i)  store a sorted/deduped `vector<int> lens[u]` per state and sum
//             unique lengths across all states, OR
//        (ii) keep `min_valid[u] = min(min_valid[u], max(len[link[u]] + 1, min_len))`
//             when starting walks only from `is_st[idx]` and deduplicating via
//             `(u, len)` hash/bitset.
//
// 6. START / END CONSTRAINED & NON-OVERLAPPING REPEATED SUBSTRINGS
//    - `firstpos[cur] = len[cur] - 1`, `firstpos[clone] = firstpos[q]`.
//      Never needs propagation (`firstpos[u]` is already `min(endpos(u))`).
//      Earliest 0-based start of P = `firstpos[u] - |P| + 1`.
//    - `lastpos[cur] = len[cur] - 1`, `lastpos[clone] = -1`; propagate in
//      reverse topological order: `lastpos[link[u]] = max(lastpos[link[u]], lastpos[u])`.
//      Latest 0-based start of P = `lastpos[u] - |P| + 1`.
//    - Longest NON-OVERLAPPING repeated substring: state `u` has two disjoint
//      occurrences of length L iff `lastpos[u] - firstpos[u] >= L`.
//      Answer = `max_{u=1..sz-1} min(len[u], lastpos[u] - firstpos[u])` in O(N)!
//
// 7. K-TH LEXICOGRAPHICAL SUBSTRING (DISTINCT & NON-DISTINCT)
//    - DAG DP `dp[u]` in reverse topological order:
//      * DISTINCT: `weight[u] = (u == 0 ? 0 : 1)`;
//        `dp[u] = weight[u] + sum_c dp[nxt[u][c]]`.
//      * NON-DISTINCT (with repetitions, CF 128B): `weight[u] = (u == 0 ? 0 : cnt[u])`;
//        `dp[u] = weight[u] + sum_c dp[nxt[u][c]]`.
//        Cap `dp[u] = min(dp[u], INF_K)` (`INF_K = 4e18`) to prevent `ll` overflow.
//    - Walk greedily from `u = 0`, `c = 0..25`:
//        if `k <= dp[nxt[u][c]]`: append `'a' + c`, `u = nxt[u][c]`,
//        if `k <= weight[u]` stop, else `k -= weight[u]`;
//        else `k -= dp[nxt[u][c]]`.
//
// 8. SUFFIX LINK TREE (PARENT TREE) MANIPULATIONS
//    - KEY DUALITY: The Suffix Link Tree of `SAM(S)` IS the compressed Suffix
//      Tree of `reverse(S)`.
//    - `endpos(u)` = union of `{firstpos[v]}` over all NON-CLONE nodes `v` in
//      the subtree of `u` in the Suffix Link Tree!
//    - O(log N) Substring-to-State Mapping (`get_state_for_substring(l, r)`):
//      Store `prefix_state[i]` for `S[0..i]` and build Binary Lifting `up[u][j]`
//      on `link[]`. Start at `u = prefix_state[r]` and lift while
//      `len[up[u][j]] >= r - l + 1`.
//    - `[L, R]` Range Occurrence Queries ("Does / how many times does P occur
//      completely inside `S[L..R]`?"):
//      P occurs inside `S[L..R]` iff `endpos(u)` contains an index in
//      `[L + |P| - 1, R]`. Two standard ways to answer this on the Link Tree:
//      * Method A (Persistent Segment Tree Merging, online O(log N) per query):
//          // For each non-clone state `u`: insert `firstpos[u]` into `root[u]`.
//          // Process `u` in reverse topological order (`ord[sz-1 .. 1]`):
//          //   `root[link[u]] = merge(root[link[u]], root[u]);` (create new nodes!)
//          // Query: `range_sum(root[u], L + |P| - 1, R)` (or `> 0` for existence).
//      * Method B (DSU on Tree / Euler Tour + Offline BIT or Merge Sort Tree):
//          // Run DFS on `inv_link` to assign `tin[u]..tout[u]`; place `firstpos[v]`
//          // at `tin[v]` for every non-clone `v`. Now `endpos(u)` is the 1D range
//          // `[tin[u], tout[u]]`, so checking `[L + |P| - 1, R]` is a 2D range
//          // count query solvable offline with BIT in O((N + Q) log N)!
//
// 9. GENERALIZED SAM & LINK-TREE PROPAGATION FOR MULTIPLE STRINGS
//    - Method A (`struct GenSAM`, Reset `last = 0` between strings - preferred):
//      MUST handle existing transition `nxt[last][c] != -1`:
//        * If `len[last] + 1 == len[q]`: set `last = q` (NO new state!).
//        * Else: create `clone` of `q` with `len[clone] = len[last] + 1`,
//          redirect `last`'s suffix-link chain pointing to `q`, set
//          `link[q] = clone`, set `last = clone` (NO `cur` state created!).
//      TRAP: When tracking `last_str[u]` / `str_cnt[u]` online, ALWAYS copy
//      `last_str[clone] = last_str[q]; str_cnt[clone] = str_cnt[q];` on clone!
//    - Method B (Single-String SAM + Link-Tree Propagation, `get_lcs_of_k_strings`):
//      Build SAM on shortest string `S_0` (`global_min[u] = len[u]`).
//      For each other string `S_i`, stream `S_i` recording `curr_max[v] = max(curr_max[v], l)`,
//      propagate in reverse topo order:
//        `curr_max[link[u]] = max(curr_max[link[u]], min(len[link[u]], curr_max[u]))`
//        `global_min[u] = min(global_min[u], curr_max[u])`.
//      Answer = `max_u global_min[u]`. Runs in O(sum |S_i|) with O(|S_0|) states!
//    - Method C (Unique Separators): join with unique negative integers `-1, -2, ...`
//      in a `map<int, int>` SAM and ignore transitions crossing separators.
//
// 10. SHORTEST NON-APPEARING SUBSTRING
//    - BFS on the SAM DAG from state `0` with `seen[]` + parent pointers
//      (`c = 0..25` in order): first state with a missing transition
//      `nxt[u][c] == -1` yields the shortest & lex-smallest string NOT in S!
//    - Runs in O(sz * 26) time and O(sz) space (never store strings in queue!).
// ============================================================================

// ============================================================================
// SECTION 2: FULL O(N) LOWERCASE SUFFIX AUTOMATON BLACK BOX
// ============================================================================

// Problem: Full lowercase ('a'..'z') O(N) Suffix Automaton black box covering
//          all 19 standard operations + cyclic shifts, non-distinct K-th
//          substring, and K-string LCS via link-tree propagation.
// Idea: Dynamic vectors with flat `array<int, 26>` transitions avoid stack
//       overflow and hardcoded MAXLEN/LOG limits while keeping O(1) transitions.
// Traps:
//   - Lowercase 'a'..'z' only! For arbitrary chars use `Suffix_Automaton.cpp`.
//   - Call `build_occurrences()`, `mark_terminals()`, `build_tree()`,
//     `build_lifting()` once after all `extend()` calls as needed.
//   - `kth_substring_non_distinct` caps DP sums at `INF_K = 4e18` against overflow.
// Complexity: Build O(N), Lifting O(N log N), Queries O(M) / O(log N), Space O(N).
struct SuffixAutomaton {
    static constexpr int ALPHA = 26; // UPDATE: alphabet size
    static constexpr ll INF_K = 4000000000000000000LL;

    int sz = 0, last = 0, current_idx = 0, LOG = 1;
    vector<int> len, link, firstpos, lastpos, prefix_state;
    vector<ll> cnt, paths_dist, paths_all;
    vector<array<int, ALPHA>> nxt;
    vector<char> is_terminal, is_clone;
    vector<vector<int>> inv_link, up;
    vector<int> max_rem, vis;
    int vis_timer = 0;

    SuffixAutomaton(int max_n = 0) { init(max_n); }

    void init(int max_n = 0) {
        int cap = max(2, 2 * max_n + 5);
        sz = 1;
        last = 0;
        current_idx = 0;
        LOG = 1;
        vis_timer = 0;

        len.assign(1, 0); len.reserve(cap);
        link.assign(1, -1); link.reserve(cap);
        firstpos.assign(1, -1); firstpos.reserve(cap);
        lastpos.assign(1, -1); lastpos.reserve(cap);
        cnt.assign(1, 0); cnt.reserve(cap);
        is_terminal.assign(1, 0); is_terminal.reserve(cap);
        is_clone.assign(1, 0); is_clone.reserve(cap);

        array<int, ALPHA> empty_row;
        empty_row.fill(-1);
        nxt.assign(1, empty_row); nxt.reserve(cap);

        prefix_state.clear(); prefix_state.reserve(max_n + 1);
        inv_link.clear();
        up.clear();
        paths_dist.clear();
        paths_all.clear();
        max_rem.clear();
        vis.clear();
    }

    int new_state(int l) {
        int id = sz++;
        len.push_back(l);
        link.push_back(-1);
        firstpos.push_back(-1);
        lastpos.push_back(-1);
        cnt.push_back(0);
        is_terminal.push_back(0);
        is_clone.push_back(0);
        array<int, ALPHA> row;
        row.fill(-1);
        nxt.push_back(row);
        return id;
    }

    // Amortized O(1) per character
    void extend(char ch) {
        int c = ch - 'a';
        int cur = new_state(len[last] + 1);
        firstpos[cur] = len[cur] - 1;
        lastpos[cur] = len[cur] - 1;
        cnt[cur] = 1;
        prefix_state.push_back(cur);
        current_idx++;

        int p = last;
        while (p != -1 && nxt[p][c] == -1) {
            nxt[p][c] = cur;
            p = link[p];
        }
        if (p == -1) {
            link[cur] = 0;
        } else {
            int q = nxt[p][c];
            if (len[p] + 1 == len[q]) {
                link[cur] = q;
            } else {
                int clone = new_state(len[p] + 1);
                firstpos[clone] = firstpos[q];
                lastpos[clone] = -1;
                nxt[clone] = nxt[q];
                link[clone] = link[q];
                cnt[clone] = 0;
                is_clone[clone] = 1;
                while (p != -1 && nxt[p][c] == q) {
                    nxt[p][c] = clone;
                    p = link[p];
                }
                link[q] = link[cur] = clone;
            }
        }
        last = cur;
    }

    // --- PRECOMPUTATION ---

    // O(N) counting-sort topological order (increasing length)
    vector<int> topo_order() const {
        int max_len = 0;
        for (int i = 1; i < sz; i++) max_len = max(max_len, len[i]);
        vector<int> bucket(max_len + 1, 0), ord(sz);
        for (int i = 0; i < sz; i++) bucket[len[i]]++;
        for (int i = 1; i <= max_len; i++) bucket[i] += bucket[i - 1];
        for (int i = sz - 1; i >= 0; i--) ord[--bucket[len[i]]] = i;
        return ord;
    }

    // O(N): propagates `cnt` and `lastpos` up suffix links
    void build_occurrences() {
        vector<int> ord = topo_order();
        for (int i = sz - 1; i >= 1; i--) {
            int u = ord[i];
            if (link[u] != -1) {
                cnt[link[u]] += cnt[u];
                lastpos[link[u]] = max(lastpos[link[u]], lastpos[u]);
            }
        }
    }

    // O(N): marks all suffix states
    void mark_terminals() {
        int p = last;
        while (p > 0) {
            is_terminal[p] = 1;
            p = link[p];
        }
    }

    // O(N): builds inverted suffix link tree
    void build_tree() {
        inv_link.assign(sz, {});
        for (int i = 1; i < sz; i++) inv_link[link[i]].push_back(i);
    }

    // O(N log N): builds binary lifting table for O(log N) S[l..r] queries
    void build_lifting() {
        LOG = (sz > 1 ? __lg(sz) + 2 : 1);
        up.assign(sz, vector<int>(LOG, 0));
        for (int i = 0; i < sz; i++) up[i][0] = (link[i] == -1 ? 0 : link[i]);
        for (int j = 1; j < LOG; j++) {
            for (int i = 0; i < sz; i++) up[i][j] = up[up[i][j - 1]][j - 1];
        }
    }

    // --- QUERIES ---

    // Base utility - O(|p|)
    int get_state(const string &p) const {
        int u = 0;
        for (char ch : p) {
            int c = ch - 'a';
            if (c < 0 || c >= ALPHA || nxt[u][c] == -1) return -1;
            u = nxt[u][c];
        }
        return u;
    }

    // 1. O(|p|)
    bool is_substring(const string &p) const { return get_state(p) != -1; }

    // 2. O(|p|) (requires build_occurrences)
    ll get_frequency(const string &p) const {
        int u = get_state(p);
        return (u == -1) ? 0 : cnt[u];
    }

    // 3. O(N)
    ll count_distinct() const {
        ll res = 0;
        for (int i = 1; i < sz; i++) res += len[i] - len[link[i]];
        return res;
    }

    // 4. O(N) (requires build_occurrences)
    int longest_repeating_len() const {
        int res = 0;
        for (int i = 1; i < sz; i++) {
            if (cnt[i] >= 2) res = max(res, len[i]);
        }
        return res;
    }

    // 5. O(N) (requires build_occurrences)
    string longest_repeating_str(const string &original_s) const {
        int best_len = 0, best_endpos = -1;
        for (int i = 1; i < sz; i++) {
            if (cnt[i] >= 2 && len[i] > best_len) {
                best_len = len[i];
                best_endpos = firstpos[i];
            }
        }
        return best_len == 0 ? "" : original_s.substr(best_endpos - best_len + 1, best_len);
    }

    // 6. O(|p|): 0-based earliest start index (-1 if absent)
    int first_occurrence(const string &p) const {
        if (p.empty()) return 0;
        int u = get_state(p);
        return (u == -1) ? -1 : firstpos[u] - (int)p.size() + 1;
    }

    // 7. O(|p|): 0-based latest start index (-1 if absent; requires build_occurrences)
    int last_occurrence(const string &p) const {
        if (p.empty()) return current_idx;
        int u = get_state(p);
        return (u == -1) ? -1 : lastpos[u] - (int)p.size() + 1;
    }

    // 8. O(|p|) (requires mark_terminals)
    bool is_suffix(const string &p) const {
        if (p.empty()) return true;
        int u = get_state(p);
        return (u != -1 && is_terminal[u]);
    }

    // O(|t|): returns val[i] = longest suffix of t[0..i] appearing in S
    // Feed `val` into a Max Sparse Table to answer range LCS on t[l..r] in O(log |t|).
    vector<int> lcs_array(const string &t) const {
        vector<int> val(t.size(), 0);
        int v = 0, l = 0;
        for (int i = 0; i < (int)t.size(); i++) {
            int c = t[i] - 'a';
            while (v != -1 && nxt[v][c] == -1) {
                v = link[v];
                l = (v == -1) ? 0 : len[v];
            }
            if (v == -1) {
                v = 0;
                l = 0;
            } else {
                v = nxt[v][c];
                l++;
            }
            val[i] = l;
        }
        return val;
    }

    // 9. O(|s2|): length of Longest Common Substring with s2
    int get_lcs(const string &s2) const {
        vector<int> val = lcs_array(s2);
        int best = 0;
        for (int x : val) best = max(best, x);
        return best;
    }

    // O(sum |others[i]| + K * |S|): LCS of S and all strings in `others`
    // via Suffix-Link Tree propagation (build SAM on shortest string S first).
    int get_lcs_of_k_strings(const vector<string> &others) const {
        vector<int> ord = topo_order();
        vector<int> global_min(sz);
        for (int i = 0; i < sz; i++) global_min[i] = len[i];
        vector<int> curr_max(sz, 0);
        for (const string &t : others) {
            fill(curr_max.begin(), curr_max.end(), 0);
            int v = 0, l = 0;
            for (char ch : t) {
                int c = ch - 'a';
                while (v != -1 && nxt[v][c] == -1) {
                    v = link[v];
                    l = (v == -1) ? 0 : len[v];
                }
                if (v == -1) {
                    v = 0;
                    l = 0;
                } else {
                    v = nxt[v][c];
                    l++;
                }
                curr_max[v] = max(curr_max[v], l);
            }
            for (int i = sz - 1; i >= 1; i--) {
                int u = ord[i];
                int p = link[u];
                if (p != -1) curr_max[p] = max(curr_max[p], min(len[p], curr_max[u]));
                global_min[u] = min(global_min[u], curr_max[u]);
            }
        }
        int ans = 0;
        for (int i = 1; i < sz; i++) ans = max(ans, global_min[i]);
        return ans;
    }

    // O(|q|): total occurrences in S of all DISTINCT cyclic shifts of q (CF 235C)
    ll count_cyclic_shifts(const string &q) {
        int m = (int)q.size();
        if (m == 0) return 0;
        if ((int)vis.size() < sz) vis.assign(sz, 0);
        int id = ++vis_timer;
        int v = 0, l = 0;
        ll ans = 0;
        for (int i = 0; i < 2 * m - 1; i++) {
            int c = q[i < m ? i : i - m] - 'a';
            while (v != -1 && nxt[v][c] == -1) {
                v = link[v];
                l = (v == -1) ? 0 : len[v];
            }
            if (v == -1) {
                v = 0;
                l = 0;
            } else {
                v = nxt[v][c];
                l++;
            }
            if (l > m) {
                l--;
                if (len[link[v]] == l) v = link[v];
            }
            if (l == m && vis[v] != id) {
                vis[v] = id;
                ans += cnt[v];
            }
        }
        return ans;
    }

    // DAG DP for K-th distinct/non-distinct & fixed-length smallest/largest
    void build_kth_dp() {
        vector<int> ord = topo_order();
        paths_dist.assign(sz, 0);
        paths_all.assign(sz, 0);
        max_rem.assign(sz, 0);
        for (int i = sz - 1; i >= 0; i--) {
            int u = ord[i];
            paths_dist[u] = (u == 0 ? 0 : 1);
            paths_all[u] = (u == 0 ? 0 : cnt[u]);
            max_rem[u] = 0;
            for (int c = 0; c < ALPHA; c++) {
                int v = nxt[u][c];
                if (v == -1) continue;
                paths_dist[u] = min(INF_K, paths_dist[u] + paths_dist[v]);
                paths_all[u] = min(INF_K, paths_all[u] + paths_all[v]);
                max_rem[u] = max(max_rem[u], 1 + max_rem[v]);
            }
        }
    }

    // 10. 1-indexed K-th lexicographically smallest DISTINCT substring
    string kth_substring(ll k) {
        if ((int)paths_dist.size() != sz) build_kth_dp();
        if (k <= 0 || paths_dist[0] < k) return "-1";
        string res;
        int u = 0;
        while (k > 0) {
            for (int c = 0; c < ALPHA; c++) {
                int v = nxt[u][c];
                if (v == -1) continue;
                if (k <= paths_dist[v]) {
                    res.push_back((char)('a' + c));
                    k--;
                    u = v;
                    break;
                }
                k -= paths_dist[v];
            }
        }
        return res;
    }

    // 10b. 1-indexed K-th lexicographically smallest NON-DISTINCT substring (CF 128B)
    string kth_substring_non_distinct(ll k) {
        if ((int)paths_all.size() != sz) build_kth_dp();
        if (k <= 0 || paths_all[0] < k) return "-1";
        string res;
        int u = 0;
        while (k > 0) {
            for (int c = 0; c < ALPHA; c++) {
                int v = nxt[u][c];
                if (v == -1) continue;
                if (k <= paths_all[v]) {
                    res.push_back((char)('a' + c));
                    if (k <= cnt[v]) return res;
                    k -= cnt[v];
                    u = v;
                    break;
                }
                k -= paths_all[v];
            }
        }
        return res;
    }

    void dfs_occurrences(int u, int p_len, vector<int> &res) const {
        if (!is_clone[u] && u > 0) res.push_back(firstpos[u] - p_len + 1);
        for (int v : inv_link[u]) dfs_occurrences(v, p_len, res);
    }

    // 11. O(|p| + occ log occ): all 0-based start positions of p (requires build_tree)
    vector<int> get_all_occurrences(const string &p) const {
        vector<int> res;
        if (p.empty()) return res;
        int u = get_state(p);
        if (u == -1) return res;
        dfs_occurrences(u, (int)p.size(), res);
        sort(res.begin(), res.end());
        return res;
    }

    // 12. Lexicographically smallest substring of exact length `req_len` (DP-guided)
    string smallest_substring(int req_len) {
        if (req_len == 0) return "";
        if ((int)max_rem.size() != sz) build_kth_dp();
        if (req_len < 0 || max_rem[0] < req_len) return "-1";
        string res;
        int u = 0;
        for (int i = 0; i < req_len; i++) {
            int need = req_len - 1 - i;
            for (int c = 0; c < ALPHA; c++) {
                int v = nxt[u][c];
                if (v != -1 && max_rem[v] >= need) {
                    res.push_back((char)('a' + c));
                    u = v;
                    break;
                }
            }
        }
        return res;
    }

    // 13. Lexicographically largest substring of exact length `req_len` (DP-guided)
    string largest_substring(int req_len) {
        if (req_len == 0) return "";
        if ((int)max_rem.size() != sz) build_kth_dp();
        if (req_len < 0 || max_rem[0] < req_len) return "-1";
        string res;
        int u = 0;
        for (int i = 0; i < req_len; i++) {
            int need = req_len - 1 - i;
            for (int c = ALPHA - 1; c >= 0; c--) {
                int v = nxt[u][c];
                if (v != -1 && max_rem[v] >= need) {
                    res.push_back((char)('a' + c));
                    u = v;
                    break;
                }
            }
        }
        return res;
    }

    // 14. O(sz * ALPHA) BFS: shortest & lex-smallest string NOT appearing in S
    string shortest_non_appearing() const {
        vector<int> par(sz, -1), pchar(sz, -1);
        vector<char> seen(sz, 0);
        queue<int> q;
        q.push(0);
        seen[0] = 1;
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            for (int c = 0; c < ALPHA; c++) {
                int v = nxt[u][c];
                if (v == -1) {
                    string res(1, (char)('a' + c));
                    for (int cur = u; cur != 0; cur = par[cur]) {
                        res.push_back((char)('a' + pchar[cur]));
                    }
                    reverse(res.begin(), res.end());
                    return res;
                }
                if (!seen[v]) {
                    seen[v] = 1;
                    par[v] = u;
                    pchar[v] = c;
                    q.push(v);
                }
            }
        }
        return "";
    }

    // 15. O(N): count distinct substrings of exact length L
    int count_distinct_of_length(int L) const {
        if (L == 0) return 1;
        int res = 0;
        for (int i = 1; i < sz; i++) {
            if (len[link[i]] < L && L <= len[i]) res++;
        }
        return res;
    }

    // 16. O(log N): exact SAM state representing S[l..r] (requires build_lifting)
    int get_state_for_substring(int l, int r) const {
        int req_len = r - l + 1;
        int u = prefix_state[r];
        for (int j = LOG - 1; j >= 0; j--) {
            if (len[up[u][j]] >= req_len) u = up[u][j];
        }
        return u;
    }

    // 17. O(log N): occurrence count of S[l..r] in S (requires build_occurrences + build_lifting)
    ll query_frequency(int l, int r) const {
        return cnt[get_state_for_substring(l, r)];
    }
};

// ============================================================================
// SECTION 3: GENERALIZED SAM (MULTIPLE STRINGS + K-STRING LCS)
// ============================================================================

// Problem: Build one Suffix Automaton over K lowercase strings without
//          separators, and find the Longest Common Substring of all K strings.
// Idea: Reset `last = 0` before each string. When `nxt[last][c]` already exists,
//       NEVER create a duplicate `cur` state: reuse `q` if `len[last] + 1 == len[q]`,
//       else clone `q` and set `last = clone`. Track `last_str[u]` while walking
//       up suffix links to count how many distinct strings contain state `u`.
// Traps:
//   - Standard single-string `extend()` corrupts the automaton on multiple strings
//     when `nxt[last][c] != -1`; ALWAYS use `extend_gen()`.
//   - Empty string in input makes K-string LCS equal to 0.
// Complexity: Build + K-string LCS in O(sum |S_i|), Space O(sum |S_i|).
struct GenSAM {
    static constexpr int ALPHA = 26; // UPDATE: alphabet size
    int sz = 0, last = 0;
    vector<int> len, link, last_str, str_cnt;
    vector<array<int, ALPHA>> nxt;

    GenSAM(int total_len = 0) { init(total_len); }

    void init(int total_len = 0) {
        int cap = max(2, 2 * total_len + 5);
        sz = 1;
        last = 0;
        len.assign(1, 0); len.reserve(cap);
        link.assign(1, -1); link.reserve(cap);
        last_str.assign(1, -1); last_str.reserve(cap);
        str_cnt.assign(1, 0); str_cnt.reserve(cap);
        array<int, ALPHA> row;
        row.fill(-1);
        nxt.assign(1, row); nxt.reserve(cap);
    }

    int new_state(int l) {
        int id = sz++;
        len.push_back(l);
        link.push_back(-1);
        last_str.push_back(-1);
        str_cnt.push_back(0);
        array<int, ALPHA> row;
        row.fill(-1);
        nxt.push_back(row);
        return id;
    }

    void reset_last() { last = 0; }

    int extend_gen(char ch) {
        int c = ch - 'a';
        if (nxt[last][c] != -1) {
            int q = nxt[last][c];
            if (len[last] + 1 == len[q]) {
                last = q;
            } else {
                int clone = new_state(len[last] + 1);
                nxt[clone] = nxt[q];
                link[clone] = link[q];
                last_str[clone] = last_str[q];
                str_cnt[clone] = str_cnt[q];
                int p = last;
                while (p != -1 && nxt[p][c] == q) {
                    nxt[p][c] = clone;
                    p = link[p];
                }
                link[q] = clone;
                last = clone;
            }
            return last;
        }
        int cur = new_state(len[last] + 1);
        int p = last;
        while (p != -1 && nxt[p][c] == -1) {
            nxt[p][c] = cur;
            p = link[p];
        }
        if (p == -1) {
            link[cur] = 0;
        } else {
            int q = nxt[p][c];
            if (len[p] + 1 == len[q]) {
                link[cur] = q;
            } else {
                int clone = new_state(len[p] + 1);
                nxt[clone] = nxt[q];
                link[clone] = link[q];
                last_str[clone] = last_str[q];
                str_cnt[clone] = str_cnt[q];
                while (p != -1 && nxt[p][c] == q) {
                    nxt[p][c] = clone;
                    p = link[p];
                }
                link[q] = link[cur] = clone;
            }
        }
        last = cur;
        return cur;
    }

    void add_string(const string &s, int id) {
        reset_last();
        for (char ch : s) {
            int u = extend_gen(ch);
            for (int v = u; v > 0 && last_str[v] != id; v = link[v]) {
                last_str[v] = id;
                str_cnt[v]++;
            }
        }
    }

    int lcs_of_all(int num_strings) const {
        if (num_strings <= 0) return 0;
        int best = 0;
        for (int i = 1; i < sz; i++) {
            if (str_cnt[i] == num_strings) best = max(best, len[i]);
        }
        return best;
    }
};
// ==========================================================================
// [EXTRA] 6 HIGH-VALUE SAM ADD-ONS (PRINT-READY, <= 78 CHARS/LINE)
// ==========================================================================

// 1. ONLINE DISTINCT COUNT & SUM OF LENGTHS -- O(1) PER `extend(ch)`
// Cloning splits `(len[link[q]], len[q]]` into two disjoint intervals so the
// total contribution of all old states is INVARIANT! Only `cur` adds new
// substrings right after `last = cur;`:
//   long long L = len[link[cur]] + 1, R = len[cur];
//   online_distinct += (R - L + 1);
//   online_sum_len  += (R - L + 1) * (L + R) / 2;

// 2. TRUE O(L log L) `str_cnt` IN `GenSAM` (FIXES O(L sqrt L) TLE TRAP!)
// Step 1: Call `extend_gen(ch)` for all K strings (WITHOUT the `link` walk!).
// Step 2: Build Suffix Link Tree (`inv_link`) + Euler Tour `tin[]` + `lca`.
// Step 3: For each string `s`: walk `u = nxt[u][c]` collecting all prefix
//         states into `nodes`, sort `nodes` by `tin[u]` & unique:
//           for (int u : nodes) diff[u]++;
//           for (int i = 1; i < (int)nodes.size(); ++i)
//               diff[lca_link(nodes[i - 1], nodes[i])]--;
// Step 4: One bottom-up pass in reverse `topo_order`:
//           diff[link[u]] += diff[u];
// Now `diff[u]` == exact number of distinct strings containing state `u`!
// (Bonus: LCS of >= X strings out of K -> `max` of `len[u]` with `diff[u]>=X`.)

// 3. PERSISTENT SEGTREE MERGE ON SUFFIX LINK TREE (ONLINE S[L..R] QUERIES)
// Answers "count / existence of P inside S[L..R]" in O(log N) online, and
// CF 700E (Cool Slogans: check if state `v` occurs >= 2 times in `u` via
// `pst_qry(root[v], firstpos[u] - len[u] + len[v], firstpos[u] - 1) > 0`).
struct PSTNode { int l = 0, r = 0, sum = 0; };
vector<PSTNode> ptr_tr(1); // Reserve ~40 * N! Node 0 = empty.

int pst_add(int pos, int lx, int rx) {
    int cur = (int)ptr_tr.size();
    ptr_tr.push_back({0, 0, 1});
    if (lx == rx) return cur;
    int m = (lx + rx) >> 1;
    if (pos <= m) { int L = pst_add(pos, lx, m);     ptr_tr[cur].l = L; }
    else          { int R = pst_add(pos, m + 1, rx); ptr_tr[cur].r = R; }
    return cur;
}
int pst_merge(int a, int b, int lx, int rx) {
    if (!a || !b) return a | b;
    int cur = (int)ptr_tr.size();
    ptr_tr.push_back({0, 0, 0}); // New node preserves children's trees!
    if (lx == rx) { ptr_tr[cur].sum = ptr_tr[a].sum + ptr_tr[b].sum; return cur; }
    int m = (lx + rx) >> 1;
    int L = pst_merge(ptr_tr[a].l, ptr_tr[b].l, lx, m);
    int R = pst_merge(ptr_tr[a].r, ptr_tr[b].r, m + 1, rx);
    ptr_tr[cur].l = L; ptr_tr[cur].r = R;
    ptr_tr[cur].sum = ptr_tr[L].sum + ptr_tr[R].sum;
    return cur;
}
int pst_qry(int u, int ql, int qr, int lx, int rx) {
    if (!u || qr < lx || rx < ql) return 0;
    if (ql <= lx && rx <= qr) return ptr_tr[u].sum;
    int m = (lx + rx) >> 1;
    return pst_qry(ptr_tr[u].l, ql, qr, lx, m)
         + pst_qry(ptr_tr[u].r, ql, qr, m + 1, rx);
}
// Build (call after extend() all n chars, 0..n-1):
//   vector<int> root(sam.sz, 0);
//   for (int u = 1; u < sam.sz; ++u)
//       if (!sam.is_clone[u]) root[u] = pst_add(sam.firstpos[u], 0, n - 1);
//   auto ord = sam.topo_order();
//   for (int i = sam.sz - 1; i >= 1; --i) {
//       int u = ord[i], p = sam.link[u];
//       if (p > 0) root[p] = pst_merge(root[p], root[u], 0, n - 1);
//   }
// Query P (state u, len m) inside S[L..R]:
//   int cnt = (R - L + 1 < m) ? 0 : pst_qry(root[u], L + m - 1, R, 0, n - 1);

// 4. SHORTEST UNIQUE SUBSTRING & ALL-LENGTHS DISTINCT COUNT -- O(N)
string shortest_unique_sam(const SuffixAutomaton &sam, const string &s) {
    int best = 1e9, pos = -1; // requires build_occurrences()
    for (int u = 1; u < sam.sz; ++u) {
        if (sam.cnt[u] == 1) {
            int L = sam.len[sam.link[u]] + 1;
            if (L < best) best = L, pos = sam.firstpos[u] - L + 1;
        }
    }
    return pos == -1 ? "" : s.substr(pos, best);
}
vector<int> distinct_per_len_sam(const SuffixAutomaton &sam, int n) {
    vector<int> diff(n + 2, 0);
    for (int u = 1; u < sam.sz; ++u)
        diff[sam.len[sam.link[u]] + 1]++, diff[sam.len[u] + 1]--;
    for (int L = 1; L <= n; ++L) diff[L] += diff[L - 1];
    diff.resize(n + 1);
    return diff;
}

// 5. GAME THEORY (GRUNDY / NIM) ON SAM DAG -- O(26 * N)
// Two players append a char to stay a substring of S; no move loses.
// Winner from state 0 iff `g[0] != 0` (XOR `g[0]` across multiple strings).
vector<int> sam_grundy(const SuffixAutomaton &sam) {
    auto ord = sam.topo_order();
    vector<int> g(sam.sz, 0);
    for (int i = sam.sz - 1; i >= 0; --i) {
        int u = ord[i], mask = 0;
        for (int c = 0; c < SuffixAutomaton::ALPHA; ++c)
            if (sam.nxt[u][c] != -1) mask |= (1 << g[sam.nxt[u][c]]);
        g[u] = __builtin_ctz(~mask); // mex in O(1), out-degree <= 26 < 31
    }
    return g;
}

// 6. MIN PARTITION OF `t` INTO SUBSTRINGS OF `s` -- O(|s| + |t|)
// Since `dp[]` is monotonic non-decreasing (prefix of valid substr is valid),
// `dp[i] = 1 + dp[i - val[i - 1]]` directly (NO SegTree / deque needed!).
int min_partition_from_s(const SuffixAutomaton &sam, const string &t) {
    auto val = sam.lcs_array(t);
    int m = (int)t.size();
    vector<int> dp(m + 1, 0);
    for (int i = 1; i <= m; ++i) {
        if (val[i - 1] == 0) return -1;
        dp[i] = 1 + dp[i - val[i - 1]];
    }
    return dp[m];
}

// BONUS NOTE -- SUFFIX ARRAY FROM SAM IN O(N * ALPHA):
// Build SAM on `reverse(S)`. Its Suffix Link Tree IS the Suffix Tree of `S`!
// Sort each node `u`'s `inv_link[u]` children by edge first char
// `rev_s[firstpos[v] - len[u]]`, then DFS: non-clone nodes visited in order
// give `sa[]` of `S` (where start index in `S` is `n - 1 - firstpos[v]`).

// ==========================================================================
// [DEEP DIVE] SUFFIX LINK TREE (PARENT TREE) -- MENTAL MODEL & RECIPES
// ==========================================================================
// 1. TWO DIFFERENT GRAPHS ON THE EXACT SAME NODES [0 .. sz-1]:
//    - Transition DAG (`nxt[u][c]`): walk to append a char at the END.
//    - Suffix Link Tree (`link[u]`): real tree rooted at 0; parent(u)=link[u].
//
// 2. CHILD `u` VS PARENT `link[u]` (WHY IT'S A TREE):
//    - Node `u` holds substrings sharing the exact same ending set `endpos`.
//    - Cutting chars from the FRONT of `u` until it appears in MORE places
//      in `S` lands you in parent `link[u]`.
//    - Since `len[link[u]] < len[u]` -> NO cycles -> `link[]` is a tree
//      rooted at 0!
//    - Any node `v` in `u`'s subtree <=> `u` is a SUFFIX of `v`.
//
// 3. GOLDEN RULE (EXACTLY LIKE AHO-CORASICK FAIL TREE!):
//    - Real (non-clone) nodes (`cnt=1, is_clone=0`) are the endpoints of the
//      prefixes of `S`: `S[0..0], S[0..1], ..., S[0..n-1]`.
//    - Clones (`cnt=0, is_clone=1`) ONLY split classes (never a new endpos).
//    - For any substring `u` to end at index `i`, `u` MUST be a suffix of
//      prefix `S[0..i]` <=> prefix node `i` sits INSIDE `u`'s subtree in the
//      Suffix Link Tree!
//    - Duality: Link Tree of `SAM(S)` == Compressed Suffix Tree of `rev(S)`.
//
// 4. EVERY SAM PROBLEM BECOMES A STANDARD TREE PROBLEM ON LINK TREE:
//    - Occurrences `cnt[u]`     = # of real nodes in `u`'s subtree (sum up).
//    - Last endpos `lastpos[u]` = max index of real nodes in `u`'s subtree.
//    - Locate `S[l..r]` state   = start at `prefix[r]`, binary-lift `link`
//                                 to highest ancestor with `len >= r - l + 1`.
//    - Longest Common Suffix of `S[0..i]` & `S[0..j]`:
//                               = `len[LCA(prefix[i], prefix[j])]` on Link Tree!
//    - Does `P` (state `u`) occur inside `S[L..R]`?
//                               = "Does `u`'s subtree contain a real node
//                                  with index in `[L + |P| - 1, R]`?"
//                                  -> Euler Tour + BIT or PST Merge!
//
// 5. TWO WAYS TO PROCESS THE LINK TREE:
//    A) NO-DFS Bottom-Up (Fastest, zero stack risk, NO `inv_link` needed):
//       Counting-sort by `len[u]` (`topo_order()`), iterate `sz-1 .. 1` so
//       every child `u` runs strictly BEFORE `link[u]`.
//       Use for: `cnt` (sum), `lastpos` (max), `mx_val` (max), PST merge.
//    B) Explicit `inv_link` DFS + Euler Tour `[tin[u], tout[u]]`:
//       Use for: 1D subtree ranges, Link-Tree LCA, DSU on Tree, listing occs.

// --- [SLT-1] Explicit Link Tree + Euler Tour (`[tin[u], tout[u]]`) ---
vector<int> slt_tin, slt_tout, slt_ord;
int slt_timer;

void build_slt_euler(SuffixAutomaton &sam) {
    sam.build_tree(); // populates sam.inv_link[0..sz-1]
    slt_tin.assign(sam.sz, 0);
    slt_tout.assign(sam.sz, 0);
    slt_ord.clear();
    slt_timer = 0;
    auto dfs = [&](auto &&self, int u) -> void {
        slt_tin[u] = slt_timer++;
        slt_ord.push_back(u);
        for (int v : sam.inv_link[u]) self(self, v);
        slt_tout[u] = slt_timer - 1; // inclusive subtree [tin[u], tout[u]]
    };
    dfs(dfs, 0);
}

// --- [SLT-2] Longest Common Suffix of S[0..i] & S[0..j] via Link-Tree LCA -
// Requires `sam.build_lifting()` + `build_slt_euler(sam)` -> O(log N) LCA.
bool slt_is_anc(int u, int v) {
    return slt_tin[u] <= slt_tin[v] && slt_tin[v] <= slt_tout[u];
}
int slt_lca(const SuffixAutomaton &sam, int u, int v) {
    if (slt_is_anc(u, v)) return u;
    if (slt_is_anc(v, u)) return v;
    for (int j = sam.LOG - 1; j >= 0; --j)
        if (!slt_is_anc(sam.up[u][j], v)) u = sam.up[u][j];
    return sam.up[u][0];
}
int lcs_of_prefixes(const SuffixAutomaton &sam, int i, int j) {
    return sam.len[slt_lca(sam, sam.prefix_state[i], sam.prefix_state[j])];
}
// Bonus: Build SAM on `reverse(S)` -> `lcs_of_prefixes` gives O(log N)
//        LCP of any two suffixes of `S`!

// --- [SLT-3] 5 KILLER RECIPES ON THE SUFFIX LINK TREE ---
//  1. Subtree Aggregates (O(N), NO DFS):
//       for (int i = sz-1; i >= 1; --i) { int u = ord[i], p = link[u];
//           cnt[p] += cnt[u];
//           lastpos[p] = max(lastpos[p], lastpos[u]);
//       }
//  2. Locate State of Arbitrary Substring `S[l..r]` (O(log N)):
//       Start at `u = prefix_state[r]`, lift `up[u][j]` while
//       `len[up[u][j]] >= r - l + 1`.
//  3. Count / Check Occurrences of `P` (state `u`, len `m`) inside `S[L..R]`:
//       Count non-clone `v` in `[tin[u], tout[u]]` with `firstpos[v]` in
//       `[L + m - 1, R]`:
//       - Offline: sweep `pos = 0..n-1` adding `+1` at `tin[prefix[pos]]`
//         in BIT; query `[tin[u], tout[u]]` at `R` minus `L + m - 2`.
//       - Online: Persistent SegTree Merge bottom-up on Link Tree -> O(log N).
//  4. Distinct-String Count in GenSAM WITHOUT O(L sqrt L) TLE:
//       Collect prefix states of `s` -> sort by `slt_tin` & unique ->
//       `diff[nodes[i]]++`, `diff[slt_lca(nodes[i-1], nodes[i])]--` -> one
//       bottom-up pass `diff[link[u]] += diff[u]` -> O(L log L) guaranteed!
//  5. Suffix Tree / Suffix Array of `S` from SAM of `reverse(S)` (O(N * A)):
//       Sort `inv_link[u]` by edge first char `rev_s[firstpos[v] - len[u]]`,
//       DFS: non-clone nodes visited in order give `sa[]` with start index
//       `n - 1 - firstpos[v]`.