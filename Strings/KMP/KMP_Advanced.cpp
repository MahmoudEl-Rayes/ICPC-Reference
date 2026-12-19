// ============================================================================
// Advanced KMP & String Combinatorics Toolkit
// ============================================================================
// When to use:
//   1. `bitsetWildcardMatch`: '?' wildcard pattern matching via Shift-And.
//   2. `BorderTreeLCA`: online longest common border of two prefixes via LCA.
//   3. `PeriodicityEngine`: O(log N) border AP decomposition, O(1) exact
//      period check, and Fine & Wilf periodicity lemma.
//   4. `buildBorderTree`: explicit failure-tree adjacency list (nodes 0..N).
//   5. `computeShortestBorder`: shortest non-empty border for every prefix.
//   6. `restoreStringFromPi`: lex-smallest lowercase string matching a pi array.
//   7. `countStringsAvoidingPattern`: KMP automaton + matrix exponentiation.
//   8. `maxPrefixRepetitions`: max k with s[0..i] = A^k for every prefix.
//   9. `disjointMatch`: maximum number of non-overlapping occurrences.
//
// Complexities (N = |s| or |t|, M = |pat|):
//   - computePi / buildBorderTree / computeShortestBorder /
//     maxPrefixRepetitions / disjointMatch:  O(N) (or O(N + M))
//   - buildKMPAutomaton:                     O(M * 26)
//   - bitsetWildcardMatch:                   O(N * M / 64 + 256 * M)
//   - BorderTreeLCA:                         O(N log N) build, O(log N) query
//   - PeriodicityEngine:                     O(N) build, O(log N) APs, O(1) period
//   - restoreStringFromPi:                   O(N * 26)
//   - countStringsAvoidingPattern:           O(M^3 log N)
//
// Indexing & Traps:
//   - Border tree nodes `0..N` represent 1-based prefix lengths (root = `0`);
//     `pi[i]` and `getBorderProgressions(idx)` use 0-based string indices.
//   - Update `MAX_PAT_BITSET` (`>= |pat|`) and `MOD` as needed per problem.
//   - `buildKMPAutomaton`, `restoreStringFromPi`, and `countStringsAvoidingPattern`
//     assume lowercase English letters `'a'..'z'`.
// ============================================================================

// Problem: Compute the KMP prefix function `pi`, where `pi[i]` is the length
//          of the longest proper border of `pat[0..i]`.
// Idea: Maintain matched border length `k`, follow `k = pi[k - 1]` on mismatch,
//       and advance `k` when `pat[idx] == pat[k]`.
// Traps: `pi[0]` is `0`. Returns empty vector if `pat` is empty.
// Complexity: Time O(N), Space O(N).
vector<int> computePi(const string &pat) {
    int n = (int)pat.size();
    vector<int> pi(n, 0);
    for (int idx = 1, k = 0; idx < n; idx++) {
        while (k > 0 && pat[idx] != pat[k]) k = pi[k - 1];
        k += (pat[idx] == pat[k]);
        pi[idx] = k;
    }
    return pi;
}

// Problem: Build the offline KMP DFA `aut[state][c]` giving the next matched
//          prefix length after appending `'a' + c` from `state` in `[0..m]`.
// Idea: For `state > 0`, if `state == m` or `'a' + c != pat[state]`, copy the
//       already-computed fallback transition `aut[pi[state - 1]][c]`; otherwise
//       advance to `state + 1` on match or stay at `0`.
// Traps: Assumes lowercase `'a'..'z'` alphabet and valid `pi` of `pat`. From
//        accepting state `m`, transitions fall back via `pi[m - 1]`.
// Complexity: Time O(M * 26), Space O(M * 26).
vector<vector<int>> buildKMPAutomaton(const string &pat, const vector<int> &pi) {
    int m = (int)pat.size();
    vector<vector<int>> aut(m + 1, vector<int>(26, 0));
    for (int state = 0; state <= m; state++) {
        for (int c = 0; c < 26; c++) {
            if (state > 0 && (state == m || ('a' + c) != pat[state]))
                aut[state][c] = aut[pi[state - 1]][c];
            else
                aut[state][c] = state + (state < m && ('a' + c) == pat[state]);
        }
    }
    return aut;
}

// ----------------------------------------------------------------------------
// 1. Bitset Parallel Matching (Shift-And / Wildcard '?' in pat)
// ----------------------------------------------------------------------------
const int MAX_PAT_BITSET = 5005; // UPDATE: >= max |pat|

// Problem: Find all 0-based starting indices where `pat` (which may include
//          '?' wildcards matching any single character) occurs in `t`.
// Idea: Shift-And bit-parallel NFA simulation. Precompute `mask[c]` with bit
//       `i` set iff `pat[i] == c` or `pat[i] == '?'`. Maintain bitset `dp`
//       where bit `i` means `pat[0..i]` matches the suffix ending at `t[i]`,
//       updating `dp = ((dp << 1) | 1) & mask[t[i]]` and checking `dp[m - 1]`.
// Traps: Returns empty if `m == 0`, `m > n`, or `m > MAX_PAT_BITSET`. Update
//        `MAX_PAT_BITSET` to be `>= |pat|`. Wildcard '?' is handled only in
//        `pat`, not in `t`.
// Complexity: Time O(N * M / 64 + 256 * M), Space O(256 * M / 64).
vector<int> bitsetWildcardMatch(const string &t, const string &pat) {
    int n = (int)t.size(), m = (int)pat.size();
    vector<int> matches;
    if (m > n || m == 0 || m > MAX_PAT_BITSET) return matches;

    bitset<MAX_PAT_BITSET> mask[256];
    for (int c = 0; c < 256; c++) {
        for (int i = 0; i < m; i++) {
            if ((unsigned char)pat[i] == c || pat[i] == '?')
                mask[c].set(i);
        }
    }

    bitset<MAX_PAT_BITSET> dp;
    for (int i = 0; i < n; i++) {
        dp <<= 1;
        dp.set(0);
        dp &= mask[(unsigned char)t[i]];
        if (dp[m - 1])
            matches.push_back(i - m + 1);
    }
    return matches;
}

// ----------------------------------------------------------------------------
// 2. Border Tree with Binary Lifting (nodes 0..N = prefix lengths, root 0)
// ----------------------------------------------------------------------------
// Problem: Answer online queries for the longest common border of any two
//          prefixes `s[0..u-1]` and `s[0..v-1]`.
// Idea: Treat failure links `pi[i - 1] -> i` as a tree rooted at `0` over
//       prefix lengths `0..n` and precompute binary-lifting ancestors `up`
//       and `depth` so common border queries reduce to tree LCA.
// Traps: Node IDs `u, v` are 1-based prefix lengths in `[0..n]`. If `u == v`
//        or `u` is already a border of `v`, LCA returns `u` itself; pass
//        `pi[u - 1]` / `pi[v - 1]` to require a strictly proper border.
// Complexity: Build O(N log N) time/space; Query O(log N) time.
struct BorderTreeLCA {
    int n, LOG;
    vector<vector<int>> up;
    vector<int> depth;

    BorderTreeLCA(const vector<int> &pi) {
        n = (int)pi.size();
        LOG = (n > 0 ? __lg(n) + 2 : 1);
        up.assign(n + 1, vector<int>(LOG, 0));
        depth.assign(n + 1, 0);

        for (int i = 1; i <= n; i++) {
            int p = pi[i - 1];
            up[i][0] = p;
            depth[i] = depth[p] + 1;
        }

        for (int j = 1; j < LOG; j++) {
            for (int i = 0; i <= n; i++)
                up[i][j] = up[up[i][j - 1]][j - 1];
        }
    }

    // Problem: Return the longest common border length of prefixes `u` and `v`.
    // Idea: Equalize depths in the border tree, then binary-lift both nodes
    //       together until just below their LCA and return `up[u][0]`.
    // Traps: `u` and `v` are prefix lengths in `[0..n]` (not 0-based indices).
    //        Returns `u` if `u == v` or `u` is an ancestor of `v`.
    // Complexity: Time O(log N), Space O(1).
    int getLongestCommonBorder(int u, int v) {
        if (depth[u] < depth[v]) swap(u, v);

        for (int j = LOG - 1; j >= 0; j--) {
            if (depth[u] - (1 << j) >= depth[v])
                u = up[u][j];
        }
        if (u == v) return u;

        for (int j = LOG - 1; j >= 0; j--) {
            if (up[u][j] != up[v][j]) {
                u = up[u][j];
                v = up[v][j];
            }
        }
        return up[u][0];
    }
};

// ----------------------------------------------------------------------------
// 3. Periodicity Engine & Border Arithmetic Progressions
// ----------------------------------------------------------------------------
// Problem: Represent a descending arithmetic progression of border lengths.
// Idea: Store `first_val`, common difference `diff`, and element `count`;
//       `get(idx)` evaluates `first_val - idx * diff` in O(1).
// Traps: `idx` is 0-based and must satisfy `0 <= idx < count`.
// Complexity: Time O(1), Space O(1).
struct ArithmeticProgression {
    int first_val; // Largest border length in this progression
    int diff;      // Common difference (smallest period)
    int count;     // Number of elements

    int get(int idx) const {
        return first_val - idx * diff;
    }
};

// Problem: Precompute minimal periods and series links (`slink`) of `str` to
//          decompose prefix borders into O(log N) arithmetic progressions and
//          answer O(1) exact-period queries.
// Idea: For each prefix length `len`, `diff_arr[len] = len - pi[len - 1]` is
//       its smallest period. Compress chains with equal `diff_arr` by setting
//       `slink[len]` to the first failure-link ancestor with a different period.
// Traps: `diff_arr` and `slink` are indexed by prefix length `1..n`, while
//        `getBorderProgressions(idx)` takes a 0-based index `idx` in `[0..n-1]`.
// Complexity: Build O(N) time/space; AP query O(log N); isPeriod O(1).
struct PeriodicityEngine {
    int n;
    vector<int> pi, diff_arr, slink;

    PeriodicityEngine(const string &str) : n((int)str.size()), pi(computePi(str)) {
        diff_arr.assign(n + 1, 0);
        slink.assign(n + 1, 0);
        for (int len = 1; len <= n; len++) {
            int p = pi[len - 1];
            diff_arr[len] = len - p;
            slink[len] = (p > 0 && diff_arr[len] == diff_arr[p]) ? slink[p] : p;
        }
    }

    // Problem: Test via Fine & Wilf's periodicity lemma whether periods `p`
    //          and `q` on a string of length `len` imply period `gcd(p, q)`.
    // Idea: If `len >= p + q - gcd(p, q)`, Fine & Wilf guarantees `gcd(p, q)`
    //       is also a period; otherwise return `-1`.
    // Traps: Requires `p > 0, q > 0`. Returning `-1` only means the lemma
    //        threshold is not met, not that `gcd(p, q)` cannot be a period.
    // Complexity: Time O(log(min(p, q))), Space O(1).
    static int fineAndWilfPeriod(int p, int q, int len) {
        int g = gcd(p, q);
        if (len >= p + q - g)
            return g;
        return -1;
    }

    // Problem: Partition all non-empty borders of `s[0..idx]` into O(log N)
    //          disjoint descending arithmetic progressions.
    // Idea: Start at `curr_border = pi[idx]` and jump across each constant-diff
    //       run in O(1) using `nxt = slink[curr_border]`, emitting
    //       `{curr_border, d, (curr_border - nxt) / d}`.
    // Traps: `idx` is 0-based (`0 <= idx < n`). Returns empty if `pi[idx] == 0`.
    // Complexity: Time O(log N), Space O(log N).
    vector<ArithmeticProgression> getBorderProgressions(int idx) const {
        vector<ArithmeticProgression> aps;
        int curr_border = pi[idx];

        while (curr_border > 0) {
            int d = diff_arr[curr_border];
            int nxt = slink[curr_border];
            int cnt = (curr_border - nxt) / d;
            aps.push_back({curr_border, d, cnt});
            curr_border = nxt;
        }
        return aps;
    }

    // Problem: Check whether `s` is an exact repetition `A^(n / p)` with `|A| = p`.
    // Idea: For `p < n`, `p` is an exact full period iff `p` divides `n` and
    //       is a multiple of the minimal fractional period `n - pi[n - 1]`.
    // Traps: Checks exact full periods (`n % p == 0`), NOT fractional periods.
    //        Returns `false` for `p <= 0` or `p > n`.
    // Complexity: Time O(1), Space O(1).
    bool isPeriod(int p) const {
        if (p <= 0 || p > n) return false;
        if (p == n) return true;
        return n % p == 0 && p % (n - pi[n - 1]) == 0;
    }
};

// ----------------------------------------------------------------------------
// 4. Border Tree (Failure Tree) Adjacency List (root 0, nodes 0..N)
// ----------------------------------------------------------------------------
// Problem: Build the directed adjacency list of the KMP failure (border) tree
//          over prefix lengths `0..n` rooted at `0`.
// Idea: Add directed edge `pi[i - 1] -> i` for every prefix length `i` in
//       `[1..n]`. Prefix `u` is a border of `v` iff `u` is an ancestor of `v`.
// Traps: Nodes are 1-based prefix lengths plus root `0` (`n + 1` nodes total).
//        Edges are directed top-down only.
// Complexity: Time O(N), Space O(N).
vector<vector<int>> buildBorderTree(const vector<int> &pi) {
    int n = (int)pi.size();
    vector<vector<int>> adj(n + 1);
    for (int i = 1; i <= n; i++) {
        adj[pi[i - 1]].push_back(i);
    }
    return adj;
}

// ----------------------------------------------------------------------------
// 5. Shortest Non-Empty Border for Every Prefix (Path-Compression DP, O(N))
// ----------------------------------------------------------------------------
// Problem: For every prefix `s[0..i]`, find the length of its shortest
//          non-empty border (`0` if none exists).
// Idea: Path-compression DP along failure links: if `pi[i] == 0`, answer is
//       `0`; otherwise inherit `min_border[pi[i] - 1]` if positive, else
//       `pi[i]` itself is the shortest non-empty border.
// Traps: Output is 0-based (`min_border[i]` corresponds to `s[0..i]`). Returns
//        `0` when no non-empty border exists.
// Complexity: Time O(N), Space O(N).
vector<int> computeShortestBorder(const vector<int> &pi) {
    int n = (int)pi.size();
    vector<int> min_border(n, 0);

    for (int i = 0; i < n; i++) {
        if (pi[i] == 0) {
            min_border[i] = 0;
        } else {
            int parent_min = min_border[pi[i] - 1];
            if (parent_min > 0) {
                min_border[i] = parent_min;
            } else {
                min_border[i] = pi[i];
            }
        }
    }
    return min_border;
}

// ----------------------------------------------------------------------------
// 6. Restore Lex-Smallest Lowercase String from Pi Array ("" if invalid)
// ----------------------------------------------------------------------------
// Problem: Reconstruct the lexicographically smallest lowercase string over
//          `'a'..'z'` whose prefix function equals `pi`, or `""` if impossible.
// Idea: Start with `s[0] = 'a'`. For `i >= 1`, force `s[i] = s[pi[i] - 1]` if
//       `pi[i] > 0`; if `pi[i] == 0`, walk the failure chain of `pi[i - 1]`
//       (plus `s[0]`) to forbid letters that would create a positive border,
//       then pick the smallest allowed letter. Finally verify `computePi(s) == pi`.
// Traps: Final `computePi(s) == pi` check is mandatory because forced matches
//        can induce a longer border than `pi[i]`. Returns `""` for both empty
//        and invalid `pi`. Alphabet is fixed to `'a'..'z'`.
// Complexity: Time O(N * 26) amortized, Space O(N).
string restoreStringFromPi(const vector<int> &pi) {
    int n = (int)pi.size();
    if (n == 0) return "";
    if (pi[0] != 0) return "";

    string s = "a";

    for (int i = 1; i < n; i++) {
        if (pi[i] < 0 || pi[i] > pi[i - 1] + 1) return "";
        if (pi[i] > 0) {
            s += s[pi[i] - 1];
        } else {
            bool forbidden[26] = {};
            int k = pi[i - 1];
            while (k > 0) {
                forbidden[s[k] - 'a'] = true;
                k = pi[k - 1];
            }
            forbidden[s[0] - 'a'] = true;

            char c = 'a';
            while (c <= 'z' && forbidden[c - 'a']) {
                c++;
            }
            if (c > 'z') return "";
            s += c;
        }
    }

    if (computePi(s) != pi) return "";
    return s;
}

// ----------------------------------------------------------------------------
// 7. KMP Automaton + Matrix Exponentiation (Count Strings Avoiding Pattern)
// ----------------------------------------------------------------------------
const int MOD = 1e9 + 7; // UPDATE: problem modulo

// Problem: Square `sz x sz` matrix modulo `MOD` for automaton path counting.
// Idea: Multiply in `i-k-j` loop order, skipping zero `mat[i][k]` entries and
//       reducing sums modulo `MOD`.
// Traps: `MOD` must fit in 32-bit int so `mat[i][k] * other.mat[k][j]` fits in
//        64-bit `ll`. Both matrices must have identical dimension `sz`.
// Complexity: Time O(sz^3) per multiplication, Space O(sz^2).
struct Matrix {
    int sz;
    vector<vector<ll>> mat;

    Matrix(int size) : sz(size), mat(size, vector<ll>(size, 0)) {}

    Matrix operator*(const Matrix &other) const {
        Matrix res(sz);
        for (int i = 0; i < sz; i++) {
            for (int k = 0; k < sz; k++) {
                if (!mat[i][k]) continue;
                for (int j = 0; j < sz; j++) {
                    res.mat[i][j] = (res.mat[i][j] + mat[i][k] * other.mat[k][j]) % MOD;
                }
            }
        }
        return res;
    }
};

// Problem: Compute `base^exp` modulo `MOD` for a square matrix `base`.
// Idea: Binary exponentiation initialized to the identity matrix, squaring
//       `base` and multiplying into `res` on odd exponents.
// Traps: Requires `exp >= 0`; returns the identity matrix when `exp == 0`.
// Complexity: Time O(sz^3 log exp), Space O(sz^2).
Matrix power(Matrix base, ll exp) {
    Matrix res(base.sz);
    for (int i = 0; i < base.sz; i++) {
        res.mat[i][i] = 1;
    }

    while (exp > 0) {
        if (exp % 2 == 1) res = res * base;
        base = base * base;
        exp /= 2;
    }
    return res;
}

// Problem: Count length-`N` lowercase strings (`'a'..'z'`) that do NOT contain
//          `pat` as a substring, modulo `MOD`.
// Idea: Build the KMP automaton on safe states `0..m-1`, fill transition
//       matrix `T[u][v]` with the number of letters moving `u -> v` while
//       skipping transitions into forbidden state `m`, raise `T` to power `N`,
//       and sum `T^N[0][i]` over `0 <= i < m`.
// Traps: Returns `0` for empty `pat`. Assumes 26 lowercase letters and `MOD`;
//        update both for other alphabets or moduli.
// Complexity: Time O(M^3 log N + M * 26), Space O(M^2).
ll countStringsAvoidingPattern(ll N, const string &pat) {
    int m = (int)pat.size();
    if (m == 0) return 0;

    vector<int> pi = computePi(pat);
    vector<vector<int>> aut = buildKMPAutomaton(pat, pi);

    Matrix T(m);
    for (int state = 0; state < m; state++) {
        for (int c = 0; c < 26; c++) {
            int next_state = aut[state][c];
            if (next_state != m) {
                T.mat[state][next_state]++;
            }
        }
    }

    T = power(T, N);

    ll ans = 0;
    for (int i = 0; i < m; i++) {
        ans = (ans + T.mat[0][i]) % MOD;
    }
    return ans;
}

// ----------------------------------------------------------------------------
// 8. Max Repetitions (A^K) for All Prefixes (Border Tree DP, O(N))
// ----------------------------------------------------------------------------
// Problem: For every prefix `s[0..i]`, compute the maximum `k >= 1` such that
//          `s[0..i] = A^k` for some non-empty string `A`.
// Idea: For length `len = i + 1` and `border_len = pi[i]`, if `border_len > 0`
//       and `len - border_len` divides `len`, then `s[0..i]` adds one repeat
//       of the minimal period unit onto `s[0..border_len - 1]`, giving
//       `max_k[i] = max_k[border_len - 1] + 1`; otherwise `max_k[i] = 1`.
// Traps: Output is 0-based (`max_k[i]` is for `s[0..i]`). Requires valid `pi`
//        computed for `s`.
// Complexity: Time O(N), Space O(N).
vector<int> maxPrefixRepetitions(const string &s, const vector<int> &pi) {
    int n = (int)s.size();
    vector<int> max_k(n, 1);

    for (int i = 1; i < n; i++) {
        int len = i + 1;
        int border_len = pi[i];

        if (border_len > 0 && len % (len - border_len) == 0) {
            max_k[i] = max_k[border_len - 1] + 1;
        }
    }
    return max_k;
}

// ----------------------------------------------------------------------------
// 9. Non-Overlapping (Disjoint) Pattern Matching (Greedy KMP Reset)
// ----------------------------------------------------------------------------
// Problem: Find a maximum-size set of pairwise non-overlapping 0-based
//          starting indices of `pat` in `t`.
// Idea: Run standard KMP on `t`, but upon reaching a full match (`k == m`),
//       record `idx - m + 1` and greedily reset `k = 0` (earliest-ending
//       match is always optimal for fixed-length intervals).
// Traps: Returns empty vector if `pat` is empty or longer than `t`. Resetting
//        `k = 0` skips overlapping matches; use `k = pi[k - 1]` to include them.
// Complexity: Time O(N + M), Space O(M) excluding output.
vector<int> disjointMatch(const string &t, const string &pat) {
    vector<int> matches;
    if (pat.empty() || pat.size() > t.size()) return matches;

    vector<int> pi = computePi(pat);
    int n = (int)t.size(), m = (int)pat.size();

    for (int idx = 0, k = 0; idx < n; idx++) {
        while (k > 0 && t[idx] != pat[k]) {
            k = pi[k - 1];
        }
        k += (t[idx] == pat[k]);

        if (k == m) {
            matches.push_back(idx - m + 1);
            k = 0;
        }
    }
    return matches;
}
