// ============================================================================
// Suffix Array - Multi-String with Unique Low-ASCII Separators + LCS of K
// ============================================================================
// When to use:
//   - Building one Suffix Array over K strings simultaneously (e.g. LCS of K
//     strings, substrings appearing in >= M strings, cross-string LCP).
//   - Concatenates strings with distinct separators char(1), char(2), ...,
//     char(K), and appends final sentinel char(0) strictly smaller than all
//     separators so LCP NEVER bleeds across string boundaries.
//
// WARNING:
//   - Safe ONLY while K < 'a' (97) for lowercase strings (or K < min_char in
//     input, e.g. K < 32 for general printable ASCII).
//   - If K is large (e.g. K >= 32 or K up to 1e5), use Suffix_Array_Int.cpp
//     with unique integer separators instead!
//
// Indexing:
//   - id[pos] = 1..K (1-based string index) for real characters, 0 for
//     separator positions.
//   - Separator suffixes sort first in p[0..K-1]; skip them via `if (!id[p[i]])`.
//
// Complexity: Build O(N log N), LCS of K strings O(N log N), Space O(N log N).
// ============================================================================

#include <bits/stdc++.h>
using namespace std;

struct SuffixArray {
    int n;
    vector<int> p, c, lcp;
    vector<vector<int>> table;

    SuffixArray(string s) {
        s += char(0); // strictly smaller than all separators char(1)..char(k)
        n = s.size();
        const int alphabet = 256;
        vector<int> cnt(max(alphabet, n), 0);
        p.assign(n, 0);
        c.assign(n, 0);
        for (int i = 0; i < n; i++) cnt[(unsigned char)s[i]]++;
        for (int i = 1; i < alphabet; i++) cnt[i] += cnt[i - 1];
        for (int i = 0; i < n; i++) p[--cnt[(unsigned char)s[i]]] = i;
        c[p[0]] = 0;
        int classes = 1;
        for (int i = 1; i < n; i++) {
            if (s[p[i]] != s[p[i - 1]]) classes++;
            c[p[i]] = classes - 1;
        }
        vector<int> pn(n), cn(n);
        for (int h = 0; (1 << h) < n; ++h) {
            int len = 1 << h;
            for (int i = 0; i < n; i++) {
                pn[i] = p[i] - len;
                if (pn[i] < 0) pn[i] += n;
            }
            fill(cnt.begin(), cnt.begin() + classes, 0);
            for (int i = 0; i < n; i++) cnt[c[pn[i]]]++;
            for (int i = 1; i < classes; i++) cnt[i] += cnt[i - 1];
            for (int i = n - 1; i >= 0; i--) p[--cnt[c[pn[i]]]] = pn[i];
            cn[p[0]] = 0;
            classes = 1;
            for (int i = 1; i < n; i++) {
                pair<int, int> cur = {c[p[i]], c[(p[i] + len) % n]};
                pair<int, int> prev = {c[p[i - 1]], c[(p[i - 1] + len) % n]};
                if (cur != prev) classes++;
                cn[p[i]] = classes - 1;
            }
            c = cn;
            if (classes == n) break;
        }
        p.erase(p.begin());
        n--;
        c.resize(n);
        for (int i = 0; i < n; i++) c[p[i]] = i;
        build_lcp(s);
        build_rmq();
    }

    void build_lcp(const string &s) {
        lcp.assign(n, 0);
        int k = 0;
        for (int i = 0; i < n; i++) {
            int pos = c[i];
            if (pos == 0) { k = max(0, k - 1); continue; }
            int j = p[pos - 1];
            while (i + k < n && j + k < n && s[i + k] == s[j + k]) k++;
            lcp[pos] = k;
            k = max(0, k - 1);
        }
    }

    void build_rmq() {
        if (n == 0) return;
        int max_log = __lg(n) + 1;
        table.assign(n, vector<int>(max_log));
        for (int i = 0; i < n; i++) table[i][0] = lcp[i];
        for (int j = 1; j < max_log; j++)
            for (int i = 0; i + (1 << j) <= n; i++)
                table[i][j] = min(table[i][j - 1], table[i + (1 << (j - 1))][j - 1]);
    }

    int get_lcp(int i, int j) {
        if (i == j) return n - i;
        i = c[i];
        j = c[j];
        if (i > j) swap(i, j);
        i++;
        int len = __lg(j - i + 1);
        return min(table[i][len], table[j - (1 << len) + 1][len]);
    }
};

// Problem: Concatenate K strings with distinct separators char(1)..char(K)
//          and track each position's 1-based string ID (0 for separators).
// Idea: Distinct low-ASCII separators prevent cross-string LCP matches.
// Traps: Requires K < min_char across all input strings (e.g. K < 'a').
// Complexity: O(sum |S_i|) time and space.
string concat_strings(const vector<string> &strs, vector<int> &id) {
    string s;
    id.clear();
    int k = strs.size();
    for (int i = 1; i <= k; i++) {
        for (char ch : strs[i - 1]) {
            s += ch;
            id.push_back(i);
        }
        s += char(i);
        id.push_back(0);
    }
    return s;
}

// Problem: Longest Common Substring appearing in all K strings (K < min_char).
// Idea: Binary search answer length `mid`; scan SA resetting `timer++` and
//       `have = 0` whenever `sa.lcp[i] < mid`, stamping `vis[id[sa.p[i]]] = timer`.
// Traps: Returns "" if any string is empty or no common substring exists.
// Complexity: O(N log N) where N = sum |S_i| + K.
string lcs_k_strings(const vector<string> &strs) {
    int k = strs.size();
    if (k == 0) return "";
    if (k == 1) return strs[0];
    int hi = strs[0].size();
    for (auto &t : strs) hi = min(hi, (int)t.size());
    if (hi == 0) return "";

    vector<int> id;
    string s = concat_strings(strs, id);
    SuffixArray sa(s);

    vector<int> vis(k + 1, 0);
    int timer = 0, lo = 1, best_len = 0, best_pos = -1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2;
        int found = -1, have = 0;
        timer++;
        for (int i = 0; i < sa.n; i++) {
            if (i == 0 || sa.lcp[i] < mid) {
                timer++;
                have = 0;
            }
            int sid = id[sa.p[i]];
            if (sid && vis[sid] != timer) {
                vis[sid] = timer;
                if (++have == k) {
                    found = sa.p[i];
                    break;
                }
            }
        }
        if (found != -1) {
            best_len = mid;
            best_pos = found;
            lo = mid + 1;
        } else {
            hi = mid - 1;
        }
    }
    return best_pos == -1 ? "" : s.substr(best_pos, best_len);
}
