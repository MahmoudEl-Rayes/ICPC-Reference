// O(N^2) Longest Common Prefix (LCP) Array using DP
// Computes the LCP of any two suffixes starting at index i and index j.
// lcp[i][j] stores the length of the longest matching prefix between
// the substring starting at i and the substring starting at j.
//
// Idea:
// Iterate backwards. If s[i] == s[j], matching length is 1 + lcp[i + 1][j + 1].
// Multiplying by (s[i] == s[j]) acts as a branchless check.
//
// Classic Applications:
// 1. O(1) Substring Equality (N <= 5000): s[A..B] == s[C..D] iff lcp[A][C] >= B - A + 1.
// 2. Longest Repeated Substring: max lcp[i][j] over i != j.
// 3. Palindrome Checking: adapt to compare a string with its reverse.
//
// Complexity:
// - Time: O(N^2)
// - Space: O(N^2) (int lcp[5005][5005] takes ~100 MB; use short for ~25 MB under 64 MB limits)
//
// Usage:
// string s = "abacaba";
// build_lcp(s);
// cout << lcp[0][4]; // Compares "abacaba" and "aba" -> returns 3

#include <bits/stdc++.h>
using namespace std;

const int N = 5005;
int lcp[N][N];

void build_lcp(const string& s) {
    int n = s.size();

    // Failsafe: Clear the array boundary to 0 to prevent garbage values
    // and correctly handle multi-testcase overlaps.
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++)
            lcp[i][j] = 0;



    for (int i = n - 1; ~i; --i)
        for (int j = n - 1; ~j; --j)
            lcp[i][j] = (1 + lcp[i + 1][j + 1]) * (s[i] == s[j]);


}
