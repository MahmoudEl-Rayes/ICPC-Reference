// ============================================================================
// Suffix Array - Single String + Kasai LCP + O(1) RMQ (Clean User Template)
// ============================================================================
// When to use:
//   - Single ASCII string whose characters are all strictly greater than '$'
//     (e.g. lowercase 'a'..'z', uppercase 'A'..'Z', digits '0'..'9').
//   - For multiple strings (k < 'a'), use Suffix_Array_Multi_String.cpp.
//   - For integer arrays, arbitrary bytes (<= '$'), or large K multi-string,
//     use Suffix_Array_Int.cpp.
//
// Indexing (0-based, sentinel '$' stripped after build):
//   - p[i]   : starting index of the i-th lexicographically smallest suffix.
//   - c[i]   : rank of suffix starting at index i (c[p[i]] = i).
//   - lcp[i] : LCP(p[i], p[i - 1]) for i >= 1, with lcp[0] = 0.
//   - get_lcp(i, j) : O(1) LCP of suffixes starting at indices i and j.
//
// Complexity: Build O(N log N), Kasai LCP O(N), RMQ O(N log N), get_lcp O(1).
// ============================================================================

#include <bits/stdc++.h>
using namespace std;

struct SuffixArray {
    int n;
    vector<int> p, c, lcp;
    vector<vector<int>> table;

    SuffixArray(string s) {
        s += '$';
        n = s.size();
        const int alphabet = 256;
        vector<int> cnt(max(alphabet, n), 0);
        p.assign(n, 0);
        c.assign(n, 0);
        for (int i = 0; i < n; i++) cnt[s[i]]++;
        for (int i = 1; i < alphabet; i++) cnt[i] += cnt[i - 1];
        for (int i = 0; i < n; i++) p[--cnt[s[i]]] = i;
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
