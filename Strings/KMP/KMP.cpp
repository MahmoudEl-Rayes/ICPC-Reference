// ============================================================================
// KMP (Knuth-Morris-Pratt) & Prefix Function Toolkit
// ============================================================================
// When to use:
//   - Compute `pi[i]` = length of the longest proper border (prefix == suffix)
//     of `s[0..i]` in O(N).
//   - Linear-time exact pattern matching (including overlapping matches).
//   - Prefix periodicity (`s[0..pref-1] = A^k`, k > 1) and O(N) prefix
//     occurrence counting via failure-link DP.
//   - Concatenation tricks:
//       * Palindromic prefix / suffix: `S + '@' + rev(S)` or `rev(S) + '@' + S`.
//       * Pattern prefixes in text:    `P + '@' + T` (separator '@' absent).
//
// Complexities (N = |s| or |t|, M = |pat|):
//   - computePi:              O(N)
//   - match:                  O(N + M)
//   - printPrefixPeriods:     O(N)
//   - countPrefixOccurrences: O(N)
//   - Space:                  O(N) (or O(M) for match excluding output)
//
// Indexing & Traps:
//   - `pi[i]` is 0-based and always stores a PROPER border (`pi[i] <= i`,
//     with `pi[0] = 0`).
//   - Any sentinel separator (e.g. '@') in concatenation tricks must NEVER
//     appear in the input strings.
//   - `countPrefixOccurrences` returns a 1-based array `ans[len]` for
//     `len` in `[1..n]` (`ans[0]` is unused scratch space).
// ============================================================================

// Problem: Compute the KMP prefix function `pi` where `pi[i]` is the length of
//          the longest proper prefix of `pat[0..i]` that is also a suffix.
// Idea: Maintain the previous border length `k = pi[idx - 1]`. On mismatch,
//       follow failure links `k = pi[k - 1]` while `k > 0`; then increment `k`
//       if `pat[idx] == pat[k]` and record `pi[idx] = k`.
// Traps: `pi[0]` is always `0` (proper border only). Returns empty vector for
//        an empty pattern.
// Complexity: Time O(N), Space O(N).
vector<int> computePi(const string &pat) {
    int n = (int)pat.size();
    vector<int> pi(n, 0);
    for (int idx = 1, k = 0; idx < n; idx++) {
        while (k > 0 && pat[idx] != pat[k])
            k = pi[k - 1];
        k += (pat[idx] == pat[k]);
        pi[idx] = k;
    }
    return pi;
}

// Problem: Find all 0-based starting indices where `pat` occurs in `t`
//          (including overlapping occurrences).
// Idea: Precompute `pi` of `pat`, then scan `t` tracking current matched
//       prefix length `k`. On mismatch fall back via `k = pi[k - 1]`. When
//       `k == m`, record `idx - m + 1` and fall back to `k = pi[k - 1]`.
// Traps: Returns empty vector if `pat` is empty or longer than `t`. For
//        disjoint (non-overlapping) matches, reset `k = 0` instead of
//        `k = pi[k - 1]`.
// Complexity: Time O(N + M), Space O(M) excluding output.
vector<int> match(const string &t, const string &pat) {
    vector<int> matches;
    if (pat.empty() || pat.size() > t.size()) return matches;

    vector<int> pi = computePi(pat);
    int n = (int)t.size(), m = (int)pat.size();

    for (int idx = 0, k = 0; idx < n; idx++) {
        while (k > 0 && t[idx] != pat[k])
            k = pi[k - 1];
        k += (t[idx] == pat[k]);
        if (k == m) {
            matches.push_back(idx - m + 1);
            k = pi[k - 1];
        }
    }
    return matches;
}

// Problem: Print every prefix length `pref` and repetition count `k > 1` such
//          that `s[0..pref-1] = A^k` for some non-empty unit `A`.
// Idea: For prefix length `pref`, the minimal fractional period is
//       `diff = pref - pi[pref - 1]`. The prefix is an exact repetition iff
//       `pref % diff == 0` and `pref / diff > 1`, giving `k = pref / diff`.
// Traps: `diff` is always the smallest fractional period, but `s[0..pref-1]`
//        is a full exact repetition only when `pref % diff == 0`.
// Complexity: Time O(N), Space O(N).
void printPrefixPeriods(const string &s) {
    int n = (int)s.size();
    vector<int> pi = computePi(s);

    for (int pref = 1; pref <= n; ++pref) {
        int diff = pref - pi[pref - 1];
        if (pref % diff == 0 && pref / diff > 1) {
            cout << pref << " " << (pref / diff) << "\n";
        }
    }
}

// Problem: Count how many times each prefix `s[0..len-1]` appears as a
//          substring anywhere in `s` (returns 1-based `ans[len]` for [1..n]).
// Idea: Tally direct longest borders `ans[pi[idx]]++`, propagate counts from
//       longer prefixes to their failure-link parent `ans[pi[len - 1]] += ans[len]`
//       in decreasing length order, then add 1 for each prefix's own start at 0.
// Traps: `pi` must be the valid prefix function of `s`. `ans` is 1-based
//        (`ans[0]` is unused scratch). Propagation loop must run `n - 1` down to `1`.
// Complexity: Time O(N), Space O(N).
vector<int> countPrefixOccurrences(const string &s, const vector<int> &pi) {
    int n = (int)s.size();
    vector<int> ans(n + 1, 0);

    // Count direct arrivals at each state
    for (int idx = 0; idx < n; idx++)
        ans[pi[idx]]++;

    // Propagate occurrences backwards using the failure links
    for (int len = n - 1; len > 0; len--)
        ans[pi[len - 1]] += ans[len];

    // Add 1 for the prefix itself
    for (int len = 1; len <= n; len++)
        ans[len]++;

    return ans;
}
