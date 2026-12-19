// ============================================================================
// Advanced Z-Algorithm & String Applications Toolkit
// ============================================================================
// When to use:
//   - Linear matching & borders: `find_pattern`, `get_password_length`,
//     `find_with_one_mismatch`, `max_overlap`, `min_fractional_period`,
//     `get_all_borders`, `is_periodic_prefix`.
//   - Numeric / relative shape matching: `z_function_vector`, `find_relative_shape`.
//   - Palindrome prefix/suffix completion: `longest_palindromic_prefix/suffix`,
//     `min_chars_to_add_to_front/end`.
//   - Linear conversions: `pi_to_z`, `z_to_pi`.
//   - O(1) prefix vs substring lexicographical compare: `compare_prefix_with_substring`.
//   - Gap & wildcard matching: `count_pattern_with_gap`, `match_with_variable_gap`,
//     `match_with_wildcards`, `min_prefix_concatenations`.
//   - Short-code O(N^2) tools (N <= 5000): `count_distinct_substrings`,
//     `get_longest_previous_matches`, `longest_non_overlapping_repeat`,
//     `LZ77_factorization_lengths`, `shortest_cover` (O(N * borders)).
//   - All tandem repeats: `find_repeats` (Main-Lorentz, O(N log N + K log K)).
//   - Tree downward path matching: `TreePatternMatcher` (O(N log |P|)).
//   - Data structures: `Z_RMQSegTree`, `Z_MergeSortTree`, `DynamicHashSegTree`.
//
// Complexities (N = |text| or |s|, M = |pat|):
//   - Linear Z applications:      O(N + M) time, O(N + M) space
//   - O(N^2) Z tricks (N <= 5000): O(N^2) time, O(N) space
//   - Main-Lorentz find_repeats:  O(N log N + K log K) time, O(N log N + K) space
//   - TreePatternMatcher:         O(N log M + M) time, O(M) space
//   - Z_RMQSegTree:               O(N) build, O(log N) query
//   - Z_MergeSortTree:            O(N log N) build/space, O(log^2 N) query
//   - DynamicHashSegTree:         O(N) build, O(log N) update, O(log^2 N) LCP
//
// Indexing & Traps:
//   - Separator '#' in concatenation tricks must NEVER appear in the inputs.
//   - Standard `z_function` leaves `z[0] = 0`; set `z[0] = n` BEFORE building
//     `Z_RMQSegTree` or `Z_MergeSortTree` if queries can include index 0.
//   - For distinct substrings or repeats with N > 5000, use SA / SAM instead.
// ============================================================================

vector<int> z_function(const string &s) {
    int n = (int)s.size();
    vector<int> z(n, 0);
    int l = 0, r = 0;
    for (int i = 1; i < n; ++i) {
        if (i < r) z[i] = min(r - i, z[i - l]);
        while (i + z[i] < n && s[z[i]] == s[i + z[i]]) z[i]++;
        if (i + z[i] > r) { l = i; r = i + z[i]; }
    }
    return z;
}

// ----------------------------------------------------------------------------
// 1. Pattern Matching via Concatenation
// ----------------------------------------------------------------------------
// Problem: Find all 0-based starting indices where `pattern` occurs in `text`
//          (including overlapping occurrences).
// Idea: Run Z-algorithm on `pattern + '#' + text`. Every index `i > |pattern|`
//       with `z[i] == |pattern|` marks an exact match at `i - |pattern| - 1`.
// Traps: Separator '#' must not exist in `text` or `pattern`. Returns empty
//        vector if `pattern` is empty or longer than `text`.
// Complexity: Time O(N + M), Space O(N + M).
vector<int> find_pattern(const string &text, const string &pattern) {
    vector<int> matches;
    if (pattern.empty() || pattern.size() > text.size()) return matches;

    string combined = pattern + '#' + text;
    vector<int> z = z_function(combined);

    int p_len = (int)pattern.size();
    int comb_len = (int)combined.size();
    for (int i = p_len + 1; i < comb_len; ++i) {
        if (z[i] == p_len) {
            matches.push_back(i - p_len - 1);
        }
    }
    return matches;
}

// ----------------------------------------------------------------------------
// 2. Password Problem (Prefix = Suffix = Strictly Inside Substring)
// ----------------------------------------------------------------------------
// Problem: Find the length of the longest substring of `s` that is a prefix,
//          a suffix, AND occurs at least once strictly inside `s` (CF 126B).
// Idea: Scan `i` left-to-right tracking `max_z_in_middle = max(z[1..i-1])`.
//       Index `i` starts a border of length `n - i` iff `z[i] == n - i`. Any
//       strictly interior occurrence of length `n - i` must start at some
//       `1 <= j < i`, which exists iff `max_z_in_middle >= n - i`.
// Traps: Returns 0 if no valid substring exists (including `n <= 2`).
// Complexity: Time O(N), Space O(N).
int get_password_length(const string &s) {
    int n = (int)s.size();
    vector<int> z = z_function(s);

    int max_z_in_middle = 0;
    int ans = 0;

    for (int i = 1; i < n; ++i) {
        if (z[i] == n - i && max_z_in_middle >= n - i) {
            ans = max(ans, n - i);
        }
        max_z_in_middle = max(max_z_in_middle, z[i]);
    }
    return ans;
}

// ----------------------------------------------------------------------------
// 3. Vector Z-Algorithm & Relative Shape Matching (Difference Arrays)
// ----------------------------------------------------------------------------
// Problem: Compute the Z-array on a numeric `vector<ll>`.
// Idea: Identical Z-box `[l, r)` logic as string `z_function`, comparing `ll`
//       elements directly so large values and differences never overflow.
// Traps: `z[0]` stays `0`. Returns empty vector if `v` is empty.
// Complexity: Time O(N), Space O(N).
vector<int> z_function_vector(const vector<ll> &v) {
    int n = (int)v.size();
    vector<int> z(n, 0);
    int l = 0, r = 0;
    for (int i = 1; i < n; ++i) {
        if (i < r) z[i] = min(r - i, z[i - l]);
        while (i + z[i] < n && v[z[i]] == v[i + z[i]]) z[i]++;
        if (i + z[i] > r) { l = i; r = i + z[i]; }
    }
    return z;
}

// Problem: Find all 0-based starting indices in `text` whose subarray has the
//          exact same element-to-element differences as `pattern`.
// Idea: Convert both arrays to `ll` difference arrays `a[i] - a[i - 1]`, join
//       them with an out-of-range separator `(1LL << 60)`, and run
//       `z_function_vector`.
// Traps: `|pattern| == 1` has an empty diff array and trivially matches every
//        index `0..|text|-1`. Empty or oversized `pattern` returns empty vector.
//        Using `ll` avoids 32-bit difference overflow and separator collisions.
// Complexity: Time O(N + M), Space O(N + M).
vector<int> find_relative_shape(const vector<int> &text, const vector<int> &pattern) {
    int n = (int)text.size(), m = (int)pattern.size();
    vector<int> matches;
    if (m == 0 || m > n) return matches;
    if (m == 1) {
        for (int i = 0; i < n; ++i) matches.push_back(i);
        return matches;
    }

    const ll DIFF_SEP = (1LL << 60); // Strictly outside any 32-bit int difference
    vector<ll> combined;
    combined.reserve(n + m - 1);
    for (int i = 1; i < m; ++i) combined.push_back((ll)pattern[i] - pattern[i - 1]);
    combined.push_back(DIFF_SEP);
    for (int i = 1; i < n; ++i) combined.push_back((ll)text[i] - text[i - 1]);

    vector<int> z = z_function_vector(combined);
    int p_len = m - 1;
    int comb_len = (int)combined.size();
    for (int i = p_len + 1; i < comb_len; ++i) {
        if (z[i] == p_len) matches.push_back(i - p_len - 1);
    }
    return matches;
}

// ----------------------------------------------------------------------------
// 4. Pattern Matching with At Most 1 Mismatch (Substitution Only)
// ----------------------------------------------------------------------------
// Problem: Find all 0-based starting indices in `T` where `P` matches with at
//          most one character substitution.
// Idea: Compute forward Z on `P + '#' + T` for prefix match `l_match` and
//       backward Z on `rev(P) + '#' + rev(T)` for suffix match `r_match`.
//       Window `T[i..i+m-1]` has <= 1 mismatch iff `l_match + r_match >= m - 1`.
// Traps: Handles substitution ONLY (not insertion/deletion). Empty `P` or
//        `|P| > |T|` returns empty vector. Separator '#' must not appear in T/P.
// Complexity: Time O(N + M), Space O(N + M).
vector<int> find_with_one_mismatch(const string &T, const string &P) {
    int n = (int)T.size(), m = (int)P.size();
    if (m == 0 || m > n) return {};

    string rev_T = T, rev_P = P;
    reverse(rev_T.begin(), rev_T.end());
    reverse(rev_P.begin(), rev_P.end());

    vector<int> z_forward = z_function(P + "#" + T);
    vector<int> z_backward = z_function(rev_P + "#" + rev_T);

    vector<int> valid_positions;
    for (int i = 0; i <= n - m; i++) {
        int l_match = z_forward[m + 1 + i];
        if (l_match == m) {
            valid_positions.push_back(i);
        } else {
            // Map window end (i + m - 1) to its index in rev_T
            int rev_idx = n - 1 - (i + m - 1);
            int r_match = z_backward[m + 1 + rev_idx];
            if (l_match + r_match >= m - 1) {
                valid_positions.push_back(i);
            }
        }
    }
    return valid_positions;
}

// ----------------------------------------------------------------------------
// 5. Longest Palindromic Prefix / Suffix & Minimum Palindrome Completion
// ----------------------------------------------------------------------------
// Problem: Find the longest palindromic prefix (LPP) or suffix (LPS) of `s`,
//          and the minimum characters to prepend/append to make `s` a palindrome.
// Idea: For LPP, build `s + '#' + rev(s)` and scan `rev(s)` left-to-right: the
//       first `i` reaching the end (`i + z[i] == n`) gives the longest prefix
//       matching a suffix of `rev(s)`. Swap order (`rev(s) + '#' + s`) for LPS.
//       Min chars to add to FRONT = `|s| - LPP`; to END = `|s| - LPS`.
// Traps: Do not swap concatenation order. Separator '#' must not appear in `s`.
//        Returns 0 for empty string.
// Complexity: Time O(N), Space O(N).
int longest_palindromic_prefix(const string &s) {
    string rev_s = s;
    reverse(rev_s.begin(), rev_s.end());

    string combined = s + '#' + rev_s;
    vector<int> z = z_function(combined);

    int n = (int)combined.size();
    int m = (int)s.size();
    for (int i = m + 1; i < n; i++) {
        if (i + z[i] == n) return z[i];
    }
    return 0;
}

int longest_palindromic_suffix(const string &s) {
    string rev_s = s;
    reverse(rev_s.begin(), rev_s.end());

    string combined = rev_s + '#' + s;
    vector<int> z = z_function(combined);

    int n = (int)combined.size();
    int m = (int)s.size();
    for (int i = m + 1; i < n; i++) {
        if (i + z[i] == n) return z[i];
    }
    return 0;
}

int min_chars_to_add_to_front(const string &s) {
    return (int)s.size() - longest_palindromic_prefix(s);
}

int min_chars_to_add_to_end(const string &s) {
    return (int)s.size() - longest_palindromic_suffix(s);
}

// ----------------------------------------------------------------------------
// 6. Linear Array Conversions (Pi-Array <-> Z-Array)
// ----------------------------------------------------------------------------
// Problem: Convert a KMP prefix function `pi` directly into its Z-array `z`
//          without access to the underlying string.
// Idea: Each `pi[i] = L > 0` implies `z[i - L + 1] >= L`. Mark these maximal
//       start bounds first, then propagate internal entries left-to-right using
//       the inclusive Z-box `[l, r]` (`z[i] = max(z[i], min(r - i + 1, z[i - l]))`).
// Traps: Assumes `pi` is a valid prefix function (`0 <= pi[i] <= i`, `pi[0] == 0`).
// Complexity: Time O(N), Space O(N).
vector<int> pi_to_z(const vector<int> &pi) {
    int n = (int)pi.size();
    vector<int> z(n, 0);

    for (int i = 1; i < n; i++) {
        if (pi[i] > 0) {
            int start_idx = i - pi[i] + 1;
            z[start_idx] = max(z[start_idx], pi[i]);
        }
    }

    int l = 0, r = 0;
    for (int i = 1; i < n; i++) {
        if (i <= r) {
            z[i] = max(z[i], min(r - i + 1, z[i - l]));
        }
        if (i + z[i] - 1 > r) {
            l = i;
            r = i + z[i] - 1;
        }
    }
    return z;
}

// Problem: Convert a Z-array `z` directly into its KMP prefix function `pi`.
// Idea: A match `z[i] = L > 0` ends at `i + L - 1`, giving `pi[i + L - 1] >= L`.
//       Sweep right-to-left propagating `pi[i] = max(pi[i], pi[i + 1] - 1)` to
//       fill all intermediate border endpoints.
// Traps: Assumes `z` is a valid Z-array (`0 <= z[i] <= n - i`).
// Complexity: Time O(N), Space O(N).
vector<int> z_to_pi(const vector<int> &z) {
    int n = (int)z.size();
    vector<int> pi(n, 0);

    for (int i = 1; i < n; i++) {
        if (z[i] > 0) {
            int end_idx = i + z[i] - 1;
            pi[end_idx] = max(pi[end_idx], z[i]);
        }
    }

    for (int i = n - 2; i >= 1; i--) {
        pi[i] = max(pi[i], pi[i + 1] - 1);
    }
    return pi;
}

// ----------------------------------------------------------------------------
// 7. O(1) Lexicographical Comparison (Prefix vs Substring)
// ----------------------------------------------------------------------------
// Problem: Compare `s[0..len-1]` against `s[i..i+len-1]` in O(1) using `z`
//          (returns 0 if equal, -1 if prefix is smaller, 1 if substring is smaller).
// Idea: `lcp = z[i]` is the first mismatching offset. If `lcp >= len`, they are
//       equal; otherwise compare `s[lcp]` vs `s[i + lcp]`.
// Traps: Requires `0 <= i` and `i + len <= |s|`. Must handle `i == 0` explicitly
//        because `z[0] == 0`. Only works when one substring is a prefix.
// Complexity: Time O(1), Space O(1) auxiliary.
int compare_prefix_with_substring(int i, int len, const string &s, const vector<int> &z) {
    if (i == 0 || len <= 0) return 0;
    int lcp = z[i];
    if (lcp >= len) return 0;
    return s[lcp] < s[i + lcp] ? -1 : 1;
}

// ----------------------------------------------------------------------------
// 8. Max Suffix-Prefix Overlap (Shortest Superstring Engine)
// ----------------------------------------------------------------------------
// Problem: Given strings `a` and `b`, find the length of the longest suffix of
//          `a` that equals a prefix of `b` (for bitmask TSP superstring DP).
// Idea: Build `b + '#' + a` and scan the `a` portion left-to-right. The first
//       index `i` with `i + z[i] == |combined|` gives the longest valid overlap.
// Traps: Allows full overlap up to `min(|a|, |b|)`. Separator '#' must not
//        appear in `a` or `b`.
// Complexity: Time O(|a| + |b|), Space O(|a| + |b|).
int max_overlap(const string &a, const string &b) {
    string combined = b + "#" + a;
    vector<int> z = z_function(combined);

    int m = (int)b.size();
    int n = (int)combined.size();
    for (int i = m + 1; i < n; i++) {
        if (i + z[i] == n) return z[i];
    }
    return 0;
}

// ----------------------------------------------------------------------------
// 9. Fractional Period & All Borders
// ----------------------------------------------------------------------------
// Problem: Find the shortest fractional period of `s` (last repetition may be
//          truncated, e.g., "abcabca" -> 3) and list all non-empty borders.
// Idea: Index `i` is a fractional period iff `i + z[i] == n`, which also means
//       `z[i]` is a proper border length. Scan right-to-left for ascending order.
// Traps: Returns `0` / empty vector for empty string. `get_all_borders` includes
//        `n` itself as the last element when `n > 0`.
// Complexity: Time O(N), Space O(1) / O(N).
int min_fractional_period(const string &s, const vector<int> &z) {
    int n = (int)s.size();
    for (int i = 1; i < n; i++) {
        if (i + z[i] == n) return i;
    }
    return n;
}

vector<int> get_all_borders(const string &s, const vector<int> &z) {
    int n = (int)s.size();
    vector<int> borders;
    for (int i = n - 1; i > 0; i--) {
        if (i + z[i] == n) borders.push_back(z[i]);
    }
    if (n > 0) borders.push_back(n);
    return borders;
}

// ----------------------------------------------------------------------------
// 10. Pattern Matching with Gap (Total Pairs & Valid P1 Count)
// ----------------------------------------------------------------------------
// Problem: Given `T`, `P1`, `P2` and gap bounds `[min_gap, max_gap]`, count:
//          (A) total pairs `(i, j)` with `P1` at `i`, `P2` at `j`, and
//              `min_gap <= j - (i + |P1|) <= max_gap`;
//          (B) number of `P1` occurrences followed by at least one valid `P2`.
// Idea: Mark all `P2` start positions via Z-algorithm, build a prefix sum array
//       over them, then for each `P1` match at `i` query the window
//       `[i + |P1| + min_gap, i + |P1| + max_gap]` in O(1).
// Traps: Separator '#' must not appear in T, P1, or P2. Empty patterns or
//        `min_gap > max_gap` return 0. Use `ll` for gap endpoints to avoid
//        32-bit overflow when `max_gap` is large.
// Complexity: Time O(|T| + |P1| + |P2|), Space O(|T| + |P1| + |P2|).
ll count_pattern_with_gap(const string &T, const string &P1, const string &P2,
                          int min_gap, int max_gap) {
    int n = (int)T.size(), m1 = (int)P1.size(), m2 = (int)P2.size();
    if (m1 == 0 || m2 == 0 || m1 > n || m2 > n || min_gap > max_gap) return 0;

    vector<int> z1 = z_function(P1 + "#" + T);
    vector<int> z2 = z_function(P2 + "#" + T);

    vector<int> pref_p2(n + 1, 0);
    for (int i = 0; i < n; i++) {
        pref_p2[i + 1] = pref_p2[i] + (z2[m2 + 1 + i] == m2 ? 1 : 0);
    }

    ll valid_pairs = 0;
    for (int i = 0; i <= n - m1; i++) {
        if (z1[m1 + 1 + i] == m1) {
            ll valid_L = (ll)i + m1 + min_gap;
            ll valid_R = (ll)i + m1 + max_gap;
            if (valid_L >= n || valid_R < 0) continue;
            int L = (int)max(0LL, valid_L);
            int R = (int)min((ll)n - 1, valid_R);
            if (L <= R) valid_pairs += pref_p2[R + 1] - pref_p2[L];
        }
    }
    return valid_pairs;
}

int match_with_variable_gap(const string &T, const string &P1, const string &P2,
                            int A, int B) {
    int n = (int)T.size(), m1 = (int)P1.size(), m2 = (int)P2.size();
    if (m1 == 0 || m2 == 0 || m1 > n || m2 > n || A > B) return 0;

    vector<int> z1 = z_function(P1 + "#" + T);
    vector<int> z2 = z_function(P2 + "#" + T);

    vector<int> pref2(n + 1, 0);
    for (int i = 0; i < n; i++) {
        pref2[i + 1] = pref2[i] + (z2[m2 + 1 + i] == m2 ? 1 : 0);
    }

    int valid_p1 = 0;
    for (int i = 0; i <= n - m1; i++) {
        if (z1[m1 + 1 + i] == m1) {
            ll gap_start = (ll)i + m1 + A;
            ll gap_end = (ll)i + m1 + B;
            if (gap_start >= n || gap_end < 0) continue;
            int L = (int)max(0LL, gap_start);
            int R = (int)min((ll)n - 1, gap_end);
            if (L <= R && pref2[R + 1] - pref2[L] > 0) valid_p1++;
        }
    }
    return valid_p1;
}

// ----------------------------------------------------------------------------
// 11. Distinct Substrings in O(N^2) (Short Code for N <= 5000)
// ----------------------------------------------------------------------------
// Problem: Count the total number of distinct non-empty substrings of `s`.
// Idea: Append characters one by one. Adding `s[i]` forms `i + 1` suffixes of
//       `s[0..i]`; the number that already appeared earlier equals the max
//       Z-value of `rev(s[0..i])`. Add `(i + 1) - max_z` at each step.
// Traps: Strictly O(N^2); only use for N <= 5000 (otherwise use SAM / SA).
//        Return type must be `ll` because answer can reach N*(N+1)/2.
// Complexity: Time O(N^2), Space O(N).
ll count_distinct_substrings(const string &s) {
    int n = (int)s.size();
    ll distinct_count = 0;
    string rev_prefix = "";

    for (int i = 0; i < n; i++) {
        rev_prefix.insert(rev_prefix.begin(), s[i]);
        vector<int> z = z_function(rev_prefix);

        int max_z = 0;
        for (int j = 1; j <= i; j++) {
            max_z = max(max_z, z[j]);
        }
        distinct_count += (i + 1) - max_z;
    }
    return distinct_count;
}

// ----------------------------------------------------------------------------
// 12. Minimum Prefix Concatenations (Z-Array Jump Game Greedy)
// ----------------------------------------------------------------------------
// Problem: Find the minimum number of prefixes of `pat` that can be
//          concatenated (or overlapped) to construct `text`, or -1 if impossible.
// Idea: Run Z-algorithm on `pat + '#' + text` to get `reach[i] = z[m + 1 + i]`
//       (longest prefix of `pat` matching at `text[i]`). Solve interval covering
//       (Jump Game II): track `current_end` and `farthest`; when `i == current_end`,
//       take a jump to `farthest` (if `farthest <= current_end`, it is unreachable).
// Traps: Returns 0 if `text` is empty, -1 if `pat` is empty and `text` is not.
//        To cover `s` with proper prefixes of `s`, pass `(s, s.substr(0, n - 1))`.
//        Separator '#' must not appear in `text` or `pat`.
// Complexity: Time O(N + M), Space O(N + M).
int min_prefix_concatenations(const string &text, const string &pat) {
    int n = (int)text.size(), m = (int)pat.size();
    if (n == 0) return 0;
    if (m == 0) return -1;

    vector<int> z = z_function(pat + "#" + text);
    int jumps = 0, current_end = 0, farthest = 0;

    for (int i = 0; i < n; i++) {
        farthest = max(farthest, i + z[m + 1 + i]);
        if (i == current_end) {
            if (farthest <= current_end) return -1;
            jumps++;
            current_end = farthest;
            if (current_end >= n) return jumps;
        }
    }
    return current_end >= n ? jumps : -1;
}

// ----------------------------------------------------------------------------
// 13. Longest Previous Match (Non-Overlapping Copy-Paste DP, N <= 5000)
// ----------------------------------------------------------------------------
// Problem: For every index `i`, find the longest substring starting at `i` that
//          already appears completely within `s[0..i-1]` (no overlap past `i`).
// Idea: Concatenate `s[i..n-1] + '#' + s[0..i-1]` and run Z-algorithm. Because
//       the history portion ends at `i`, every `z` value inside it is
//       automatically capped at `i - j` (never reading past cursor `i`).
// Traps: O(N^2) time; use for N <= 5000. Separator '#' must not appear in `s`.
//        For overlapping LZ77 back-references, use `LZ77_factorization_lengths`.
// Complexity: Time O(N^2), Space O(N).
vector<int> get_longest_previous_matches(const string &s) {
    int n = (int)s.size();
    vector<int> max_match(n, 0);

    for (int i = 1; i < n; i++) {
        string pattern = s.substr(i);
        string combined = pattern + "#" + s.substr(0, i);
        vector<int> z = z_function(combined);

        int best_len = 0;
        int pattern_len = (int)pattern.size();
        for (int j = 0; j < i; j++) {
            best_len = max(best_len, z[pattern_len + 1 + j]);
        }
        max_match[i] = best_len;
    }
    return max_match;
}

// ----------------------------------------------------------------------------
// 14. O(1) Offline Prefix Period Queries
// ----------------------------------------------------------------------------
// Problem: Given precomputed `z = z_function(s)`, answer in O(1) whether the
//          prefix `s[0..R]` is an exact repetition of a period of length `P`.
// Idea: Prefix length `len = R + 1` has exact period `P` iff `len % P == 0`
//       and either `P == len` or `z[P] >= len - P`.
// Traps: Guards invalid `R` or `P <= 0` (preventing division by zero).
// Complexity: Time O(1) per query (O(N) precomputation), Space O(N).
bool is_periodic_prefix(int R, int P, const vector<int> &z) {
    int len = R + 1;
    if (len % P != 0) return false;
    if (P == len) return true;
    return z[P] >= len - P;
}

// ----------------------------------------------------------------------------
// 15. Pattern Matching on Trees (Root-to-Leaf Downward Paths)
// ----------------------------------------------------------------------------
// Problem: Given a rooted tree where each node holds a character `tree_chars[u]`
//          and a pattern `pat`, count all occurrences of `pat` along downward
//          root-to-node paths.
// Idea: Convert `z_function(pat)` to `pi` via `z_to_pi`, and precompute border
//       series links `slink` (skipping borders in the same AP with identical
//       next character). Run recursive DFS passing state `k` by value for O(1)
//       rollback across branches.
// Traps: Naive KMP fallback is O(N * |P|) on broom trees, while `slink` bounds
//        each node transition to O(log |P|) on any alphabet (incl. signed chars).
//        Matches downward paths only; does not match up-then-down paths.
// Complexity: Build O(M), DFS O(N log M), Space O(N + M).
struct TreePatternMatcher {
    string pat;
    int m;
    vector<int> pi, diff_arr, slink;
    int matches;

    TreePatternMatcher(const string &p) : pat(p), m((int)p.size()), matches(0) {
        if (m == 0) return;
        pi = z_to_pi(z_function(pat));
        diff_arr.assign(m + 1, 0);
        slink.assign(m + 1, 0);
        for (int len = 1; len <= m; len++) {
            int b = pi[len - 1];
            diff_arr[len] = len - b;
            slink[len] = (b > 0 && diff_arr[len] == diff_arr[b]) ? slink[b] : b;
        }
    }

    int next_state(int k, char c) const {
        if (m == 0) return 0;
        if (k == m) k = pi[m - 1];
        while (k > 0 && pat[k] != c) {
            int b = pi[k - 1];
            if (b > 0 && diff_arr[k] == diff_arr[b] && pat[k] == pat[b])
                k = slink[k];
            else
                k = b;
        }
        if (pat[k] == c) k++;
        return k;
    }

    void dfs(int u, int p, int k, const string &tree_chars,
             const vector<vector<int>> &adj) {
        k = next_state(k, tree_chars[u]);
        if (k == m) matches++;
        for (int v : adj[u]) {
            if (v != p) dfs(v, u, k, tree_chars, adj);
        }
    }

    int count_matches(int root, const string &tree_chars,
                      const vector<vector<int>> &adj) {
        matches = 0;
        dfs(root, -1, 0, tree_chars, adj);
        return matches;
    }
};

// ----------------------------------------------------------------------------
// 16. Longest Non-Overlapping Repeated Substring (N <= 5000)
// ----------------------------------------------------------------------------
// Problem: Find the length of the longest substring occurring at least twice
//          in `s` without overlapping.
// Idea: Run Z-algorithm on every suffix `s[i..n-1]`. For offset `j >= 1` inside
//       the suffix, the distance between the two starts is `j`, so capping at
//       `min(z[j], j)` guarantees zero overlap.
// Traps: Strictly O(N^2); use Suffix Array + Binary Search if N > 5000.
// Complexity: Time O(N^2), Space O(N).
int longest_non_overlapping_repeat(const string &s) {
    int n = (int)s.size();
    int max_len = 0;

    for (int i = 0; i < n; i++) {
        vector<int> z = z_function(s.substr(i));
        int z_len = (int)z.size();
        for (int j = 1; j < z_len; j++) {
            max_len = max(max_len, min(z[j], j));
        }
    }
    return max_len;
}

// ----------------------------------------------------------------------------
// 17. Main-Lorentz Algorithm (All Tandem Repeats W + W)
// ----------------------------------------------------------------------------
// Problem: Find all contiguous tandem repeats `W + W` in `s`, inserting
//          `{start_index, total_length}` pairs into `tandem_repeats`.
// Idea: Divide `s = u + v` at `mid = n / 2` and recurse on both halves. For
//       crossing repeats of half-length `L` with center `C <= mid`, compute
//       `lcp = LCP(v, s[mid-L..])` via Z on `v + '#' + s`, and
//       `lcs = LCS(u, u[0..mid-L-1])` via Z on `rev(u)`. Valid centers satisfy
//       `max(mid - L + 1, mid - lcs) <= C <= min(mid, mid - L + lcp)`. Reverse
//       `s` once to catch centers in the right half.
// Traps: Clear `tandem_repeats` before each testcase. Separator '#' must not
//        appear in `s`. Enumerating all K individual pairs takes O(N log N +
//        K log K) where K can be O(N^2) on "aaaa...a" (to stay O(N log N),
//        record the interval `[start_C, end_C]` instead of looping over C).
// Complexity: Time O(N log N + K log K), Space O(N log N + K).
void find_repeats(string s, int shift, set<pair<int, int>> &tandem_repeats) {
    int n = (int)s.size();
    if (n <= 1) return;

    int mid = n / 2;
    find_repeats(s.substr(0, mid), shift, tandem_repeats);
    find_repeats(s.substr(mid), shift + mid, tandem_repeats);

    // step 0: center C in left half; step 1: center in right half (reversed s)
    for (int step = 0; step < 2; step++) {
        string u = s.substr(0, mid);
        string v = s.substr(mid);
        string rev_u = u;
        reverse(rev_u.begin(), rev_u.end());

        vector<int> z_fwd = z_function(v + "#" + s);
        vector<int> z_rev_u = z_function(rev_u);

        for (int L = 1; L <= mid; L++) {
            int lcp = min(L, z_fwd[n - L + 1]);
            int lcs = (L < mid) ? min(L, z_rev_u[L]) : 0;

            if (lcp + lcs >= L) {
                int start_C = max(mid - L + 1, mid - lcs);
                int end_C = min(mid, mid - L + lcp);

                for (int C = start_C; C <= end_C; C++) {
                    int actual_start = C - L;
                    int repeat_len = 2 * L;
                    if (step == 1) {
                        actual_start = n - actual_start - repeat_len;
                    }
                    tandem_repeats.insert({shift + actual_start, repeat_len});
                }
            }
        }
        reverse(s.begin(), s.end());
        mid = n - mid;
    }
}

// ----------------------------------------------------------------------------
// 18. Shortest String Cover (Quasi-Period)
// ----------------------------------------------------------------------------
// Problem: Find the shortest substring `C` whose (possibly overlapping)
//          occurrences completely cover every character of `s` ("ababa" -> 3).
// Idea: Any cover must be a border of `s` (`z[n - L] == L`). Test border
//       lengths `L` from smallest to largest, greedily checking whether hits
//       with `z[i] >= L` bridge the entire string without leaving any gap.
// Traps: Worst-case time is O(N * #borders) <= O(N^2); fast in practice and
//        for N <= 5000. Returns 0 for empty string.
// Complexity: Time O(N * #borders), Space O(N).
int shortest_cover(const string &s) {
    int n = (int)s.size();
    vector<int> z = z_function(s);

    for (int L = 1; L <= n; L++) {
        if (L == n || z[n - L] == L) {
            bool valid = true;
            int max_reach = L;
            for (int i = 1; i <= n - L; i++) {
                if (z[i] >= L) {
                    if (i > max_reach) {
                        valid = false;
                        break;
                    }
                    max_reach = max(max_reach, i + L);
                }
            }
            if (valid && max_reach >= n) return L;
        }
    }
    return n;
}

// ----------------------------------------------------------------------------
// 19. Multiple '*' Wildcards Matching (Greedy Chunks)
// ----------------------------------------------------------------------------
// Problem: Determine if `pattern` (where '*' matches any sequence including
//          empty) matches inside `text` (implicitly behaves like `*pattern*`).
// Idea: Split `pattern` on '*' into literal chunks. Greedily match each chunk
//       at its earliest valid position in the remaining suffix of `text` via Z.
// Traps: Unanchored at start/end: if anchored matching is required, verify a
//        missing leading '*' matches at index 0 and missing trailing '*' ends
//        at `|text|`. Separator '#' must not appear in `text` or `pattern`.
// Complexity: Time O(K * N) worst-case (K = number of chunks), Space O(N + M).
bool match_with_wildcards(const string &text, const string &pattern) {
    vector<string> chunks;
    string current_chunk = "";
    for (char c : pattern) {
        if (c == '*') {
            if (!current_chunk.empty()) {
                chunks.push_back(current_chunk);
                current_chunk = "";
            }
        } else {
            current_chunk += c;
        }
    }
    if (!current_chunk.empty()) chunks.push_back(current_chunk);
    if (chunks.empty()) return true;

    int current_text_pos = 0;
    int t_len = (int)text.size();

    for (const string &chunk : chunks) {
        if (current_text_pos >= t_len) return false;
        string combined = chunk + "#" + text.substr(current_text_pos);
        vector<int> z = z_function(combined);

        int chunk_len = (int)chunk.size();
        int comb_len = (int)combined.size();
        bool found = false;
        for (int i = chunk_len + 1; i < comb_len; i++) {
            if (z[i] == chunk_len) {
                found = true;
                current_text_pos += (i - (chunk_len + 1)) + chunk_len;
                break;
            }
        }
        if (!found) return false;
    }
    return true;
}

// ----------------------------------------------------------------------------
// 20. LZ77 Factorization Lengths (Overlapping Back-References, N <= 5000)
// ----------------------------------------------------------------------------
// Problem: For every index `i`, find the longest prefix of `s[i..n-1]` matching
//          a substring starting at some earlier index `j < i` (overlaps past `i`
//          ARE allowed, e.g., "ababa" at i = 2 gives length 3 from j = 0).
// Idea: Concatenate `s[i..n-1] + '#' + s` (full `s`, not truncated at `i`) so
//       matches starting at `j < i` can extend across `i`, and take max `z`
//       over `j in [0, i - 1]` without capping at `i - j`.
// Traps: O(N^2) time; use for N <= 5000. Separator '#' must not appear in `s`.
// Complexity: Time O(N^2), Space O(N).
vector<int> LZ77_factorization_lengths(const string &s) {
    int n = (int)s.size();
    vector<int> longest_previous_match(n, 0);

    for (int i = 1; i < n; i++) {
        string pattern = s.substr(i);
        string combined = pattern + "#" + s;
        vector<int> z = z_function(combined);

        int pattern_len = (int)pattern.size();
        int max_len = 0;
        for (int j = 0; j < i; j++) {
            // No min(..., i - j) cap: LZ77 allows overlapping back-references
            max_len = max(max_len, z[pattern_len + 1 + j]);
        }
        longest_previous_match[i] = max_len;
    }
    return longest_previous_match;
}

// ----------------------------------------------------------------------------
// 21. Z-Array + RMQ Segment Tree (Range Prefix Existence)
// ----------------------------------------------------------------------------
// Problem: Answer Q queries: does the prefix of length `K` occur entirely
//          within `s[L..R]`?
// Idea: Build a Range Max Segment Tree over `z`. Prefix of length `K` fits in
//       `[L, R]` iff `max(z[L..R-K+1]) >= K`.
// Traps: Standard `z_function` leaves `z[0] = 0`; set `z[0] = n` BEFORE building
//        if single-string queries can include `L = 0`. Guards `L > R - K + 1`,
//        `K <= 0`, and empty `z`.
// Complexity: Build O(N), Query O(log N), Space O(N).
struct Z_RMQSegTree {
    int n;
    vector<int> tree;

    Z_RMQSegTree(const vector<int> &z) {
        n = (int)z.size();
        tree.assign(4 * n + 1, 0);
        if (n > 0) build(z, 1, 0, n - 1);
    }

    void build(const vector<int> &z, int node, int lx, int rx) {
        if (lx == rx) {
            tree[node] = z[lx];
            return;
        }
        int mid = lx + (rx - lx) / 2;
        build(z, 2 * node, lx, mid);
        build(z, 2 * node + 1, mid + 1, rx);
        tree[node] = max(tree[2 * node], tree[2 * node + 1]);
    }

    int query(int l, int r, int node, int lx, int rx) {
        if (lx > r || rx < l) return 0;
        if (l <= lx && rx <= r) return tree[node];
        int mid = lx + (rx - lx) / 2;
        return max(query(l, r, 2 * node, lx, mid),
                   query(l, r, 2 * node + 1, mid + 1, rx));
    }

    bool has_prefix_in_range(int L, int R, int K) {
        int valid_R = R - K + 1;
        if (L > valid_R) return false;
        return query(L, valid_R, 1, 0, n - 1) >= K;
    }
};

// ----------------------------------------------------------------------------
// 22. Z-Array + Merge-Sort Tree (Range Prefix Occurrence Counting)
// ----------------------------------------------------------------------------
// Problem: Answer Q queries: how many times does the prefix of length `K` occur
//          entirely inside `s[L..R]`?
// Idea: Store a sorted vector of Z-values at every segment tree node. Count
//       values `>= K` in `[L, R - K + 1]` via `lower_bound` on O(log N) nodes.
// Traps: Uses O(N log N) memory (watch MLE for N > 2e5). Set `z[0] = n` BEFORE
//        building if single-string queries can include `L = 0`.
// Complexity: Build O(N log N), Query O(log^2 N), Space O(N log N).
struct Z_MergeSortTree {
    int n;
    vector<vector<int>> tree;

    Z_MergeSortTree(const vector<int> &z) {
        n = (int)z.size();
        tree.assign(4 * n + 1, vector<int>());
        if (n > 0) build(z, 1, 0, n - 1);
    }

    void build(const vector<int> &z, int node, int lx, int rx) {
        if (lx == rx) {
            tree[node].push_back(z[lx]);
            return;
        }
        int mid = lx + (rx - lx) / 2;
        build(z, 2 * node, lx, mid);
        build(z, 2 * node + 1, mid + 1, rx);
        merge(tree[2 * node].begin(), tree[2 * node].end(),
              tree[2 * node + 1].begin(), tree[2 * node + 1].end(),
              back_inserter(tree[node]));
    }

    int query(int l, int r, int k, int node, int lx, int rx) {
        if (lx > r || rx < l) return 0;
        if (l <= lx && rx <= r) {
            return (int)(tree[node].end() -
                         lower_bound(tree[node].begin(), tree[node].end(), k));
        }
        int mid = lx + (rx - lx) / 2;
        return query(l, r, k, 2 * node, lx, mid) +
               query(l, r, k, 2 * node + 1, mid + 1, rx);
    }

    int count_prefix_in_range(int L, int R, int K) {
        int valid_R = R - K + 1;
        if (L > valid_R) return 0;
        return query(L, valid_R, K, 1, 0, n - 1);
    }
};

// ----------------------------------------------------------------------------
// 23. Dynamic LCP (Point Updates + Binary Search Hash Segment Tree)
// ----------------------------------------------------------------------------
// Problem: Support point character updates (`s[idx] = val`) and dynamic
//          `LCP(s[i..], s[j..])` queries online.
// Idea: Maintain a segment tree storing polynomial rolling hashes of substrings.
//       Merge left and right children via `left.hash * p[right.len] + right.hash`.
//       Binary search the LCP length using O(log N) range hash queries.
// Traps: Single-mod hash has small birthday collision risk under adversarial
//        tests (use double hashing if anti-hash tests are expected).
// Complexity: Build O(N), Update O(log N), Dynamic LCP O(log^2 N), Space O(N).
struct DynamicHashSegTree {
    struct Node {
        ll hash;
        int len;
        Node(ll h = 0, int l = 0) : hash(h), len(l) {}
    };

    const ll HASH_BASE = 311;       // UPDATE: prime > 256
    const ll HASH_MOD = 1000000321; // UPDATE: prime modulo

    int n;
    vector<Node> tree;
    vector<ll> p;

    DynamicHashSegTree(const string &s) {
        n = (int)s.size();
        p.assign(n + 1, 1);
        for (int i = 1; i <= n; i++) {
            p[i] = (p[i - 1] * HASH_BASE) % HASH_MOD;
        }
        tree.assign(4 * n + 1, Node());
        if (n > 0) build(s, 1, 0, n - 1);
    }

    Node merge(const Node &left, const Node &right) const {
        Node res;
        res.len = left.len + right.len;
        res.hash = ((left.hash * p[right.len]) % HASH_MOD + right.hash) % HASH_MOD;
        return res;
    }

    void build(const string &s, int node, int lx, int rx) {
        if (lx == rx) {
            tree[node] = Node(s[lx] + 1, 1);
            return;
        }
        int mid = lx + (rx - lx) / 2;
        build(s, 2 * node, lx, mid);
        build(s, 2 * node + 1, mid + 1, rx);
        tree[node] = merge(tree[2 * node], tree[2 * node + 1]);
    }

    void update(int idx, char val, int node, int lx, int rx) {
        if (lx == rx) {
            tree[node] = Node(val + 1, 1);
            return;
        }
        int mid = lx + (rx - lx) / 2;
        if (idx <= mid) update(idx, val, 2 * node, lx, mid);
        else update(idx, val, 2 * node + 1, mid + 1, rx);
        tree[node] = merge(tree[2 * node], tree[2 * node + 1]);
    }

    Node query(int l, int r, int node, int lx, int rx) const {
        if (lx > r || rx < l) return Node(0, 0);
        if (l <= lx && rx <= r) return tree[node];
        int mid = lx + (rx - lx) / 2;
        Node left_res = query(l, r, 2 * node, lx, mid);
        Node right_res = query(l, r, 2 * node + 1, mid + 1, rx);
        if (left_res.len == 0) return right_res;
        if (right_res.len == 0) return left_res;
        return merge(left_res, right_res);
    }

    int get_dynamic_lcp(int i, int j) const {
        if (i == j) return n - i;

        int low = 1, high = min(n - i, n - j), best_lcp = 0;
        while (low <= high) {
            int mid = low + (high - low) / 2;
            ll hash1 = query(i, i + mid - 1, 1, 0, n - 1).hash;
            ll hash2 = query(j, j + mid - 1, 1, 0, n - 1).hash;
            if (hash1 == hash2) {
                best_lcp = mid;
                low = mid + 1;
            } else {
                high = mid - 1;
            }
        }
        return best_lcp;
    }
};

int main() {
    // 1. Pattern matching & password & relative shape
    vector<int> pos = find_pattern("abacaba", "aba");
    cout << "Matches of 'aba' in 'abacaba': " << pos.size() << "\n";
    cout << "Password len ('fixprefixsuffix'): " << get_password_length("fixprefixsuffix") << "\n";
    vector<int> shape = find_relative_shape({5, 6, 8, 9, 11}, {1, 2, 4});
    cout << "Relative shape matches: " << shape.size() << "\n";

    // 2. 1-mismatch, palindrome completion, conversions, compare, overlap, borders
    cout << "1-mismatch ('abacaba', 'abc'): " << find_with_one_mismatch("abacaba", "abc").size() << "\n";
    cout << "Min add front/end ('abac'): " << min_chars_to_add_to_front("abac")
         << " / " << min_chars_to_add_to_end("abac") << "\n";
    vector<int> z = z_function("aabaaab");
    vector<int> pi = z_to_pi(z);
    cout << "pi_to_z roundtrip ok: " << (pi_to_z(pi) == z) << "\n";
    cout << "Compare prefix vs substr(4) len 3: "
         << compare_prefix_with_substring(4, 3, "aabaaab", z) << "\n";
    cout << "Max overlap ('abcde', 'cdefg'): " << max_overlap("abcde", "cdefg") << "\n";
    cout << "Fractional period ('abcabca'): "
         << min_fractional_period("abcabca", z_function("abcabca")) << "\n";

    // 3. Gap, distinct substrings, jump game, prev match, LZ77, cover, wildcards
    cout << "Gap pairs: " << count_pattern_with_gap("abxxab", "ab", "ab", 1, 3) << "\n";
    cout << "Distinct substrings ('aba'): " << count_distinct_substrings("aba") << "\n";
    cout << "Min prefix concats ('ababa' from 'aba'): "
         << min_prefix_concatenations("ababa", "aba") << "\n";
    cout << "LZ77 at idx 2 ('ababa'): " << LZ77_factorization_lengths("ababa")[2] << "\n";
    cout << "Shortest cover ('ababa'): " << shortest_cover("ababa") << "\n";
    cout << "Wildcards ('Code123forces_GM', 'Code*forces*GM'): "
         << match_with_wildcards("Code123forces_GM", "Code*forces*GM") << "\n";

    // 4. Main-Lorentz tandem repeats
    set<pair<int, int>> reps;
    find_repeats("ababa", 0, reps);
    cout << "Tandem repeats in 'ababa': " << reps.size() << "\n";

    // 5. Tree pattern matching
    vector<vector<int>> adj = {{1}, {0, 2}, {1}};
    TreePatternMatcher tpm("bc");
    cout << "Tree matches ('bc' in a-b-c): " << tpm.count_matches(0, "abc", adj) << "\n";

    // 6. Z_RMQSegTree, Z_MergeSortTree, DynamicHashSegTree
    string ds = "abacaba";
    vector<int> dz = z_function(ds);
    dz[0] = (int)ds.size();
    Z_RMQSegTree rmq(dz);
    Z_MergeSortTree mst(dz);
    cout << "Prefix 'ab' in [0..6]: exists=" << rmq.has_prefix_in_range(0, 6, 2)
         << ", count=" << mst.count_prefix_in_range(0, 6, 2) << "\n";

    DynamicHashSegTree dh("abacaba");
    cout << "Dynamic LCP(0, 4) before/after update: " << dh.get_dynamic_lcp(0, 4);
    dh.update(5, 'z', 1, 0, 6);
    cout << " / " << dh.get_dynamic_lcp(0, 4) << "\n";
    return 0;
}
