// ============================================================================
// Manacher's Algorithm (Unified Struct)
// ============================================================================
// When to use:
//   - Longest palindromic substring centered at any index in O(1).
//   - O(1) palindrome checks on any static substring s[l..r].
//   - Need distinct palindrome counts or suffix links for DP? Use
//     `Palindromic_Tree.cpp` instead.
//   - Need count of palindromes fully inside range [l, r]? Use
//     `Range_Palindrome_Queries.cpp` instead.
//   - Need dynamic point updates? Use `Hashing_LazySegTree.cpp` instead.
//
// Complexities (N = |s|):
//   - build:        O(N)
//   - GetLongest:   O(1)
//   - IsPalindrome: O(1)
//   - Space:        O(N)
//
// Indexing & Traps:
//   - 0-based string indices and INCLUSIVE intervals [l, r].
//   - `od[i]`: longest odd palindrome centered at `i` has length `2 * od[i] - 1`.
//   - `ev[i]`: longest even palindrome centered between `i` and `i + 1` has
//     length `2 * ev[i]` (`ev[n - 1]` is always 0).
//   - Sentinels '^', '#', '$' must not appear in `s` (use `vector<int>` with
//     -1/-2/-3 if input can contain those characters).
// ============================================================================

// Problem: Compute longest odd and even palindromes centered at every position
//          of a static string `s`, and answer O(1) substring palindrome queries.
// Idea: Interleave `s` with '#' and distinct boundary sentinels '^' / '$' so
//       every palindrome becomes odd-length and inner expansion needs no
//       bounds checks. Mirror known radii inside the rightmost box [2*l - r, r].
// Traps: Sentinels '^', '#', '$' must not appear in `s` (switch `ss` to
//        `vector<int>` with -1/-2/-3 if arbitrary bytes can appear).
// Complexity: Build O(N), Query O(1), Space O(N).
struct Manacher {
    vector<int> p, od, ev;

    void build(const string &s) {
        // Use vector<int> with sentinels -1/-2/-3 if input may contain '^', '#', '$'
        string ss = "^#";
        for (char c : s) {
            ss += c;
            ss += '#';
        }
        ss += '$';

        int n = (int)ss.size(), l = 0, r = 0;
        p.assign(n, 0);

        for (int i = 1; i < n - 1; ++i) {
            if (i < r) p[i] = min(r - i, p[l - (i - l)]);
            while (ss[i + p[i]] == ss[i - p[i]]) p[i]++;
            if (i + p[i] > r) l = i, r = i + p[i];
        }
        od.clear(), ev.clear();
        // Indices in ss: 2 is first char, 3 is first separator between s[0] and s[1]
        for (int i = 2; i < n - 1; i++) {
            if (i & 1) ev.push_back(p[i] / 2);
            else od.push_back(p[i] / 2);
        }
    }

    // Max palindrome length centered at `center` (odd: at center; even: between center and center + 1)
    int GetLongest(int center, bool odd = true) const {
        return p[2 * center + (odd ? 2 : 3)] - 1;
    }

    // Checks if substring s[l..r] is a palindrome (0-based inclusive)
    bool IsPalindrome(int l, int r) const {
        return (r - l + 1) <= GetLongest((l + r) / 2, l % 2 == r % 2);
    }
};

int main() {
    string s = "abbabba";
    Manacher man;
    man.build(s);

    cout << "IsPalindrome(0, 3) ['abba']: " << man.IsPalindrome(0, 3) << "\n";
    cout << "IsPalindrome(0, 6) ['abbabba']: " << man.IsPalindrome(0, 6) << "\n";
    cout << "GetLongest(3, true): " << man.GetLongest(3, true) << "\n";
    cout << "GetLongest(1, false): " << man.GetLongest(1, false) << "\n";
    return 0;
}
