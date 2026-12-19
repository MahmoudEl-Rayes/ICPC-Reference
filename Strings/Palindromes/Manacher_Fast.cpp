// ============================================================================
// Manacher's Algorithm (Functional Odd/Even Radius Arrays)
// ============================================================================
// When to use:
//   - Lightweight free-function alternative when you only want `od` and `ev`
//     radius arrays (e.g., for total palindrome count, longest palindrome
//     extraction, or O(1) `isPalindrome` checks without keeping `p`).
//   - For an all-in-one struct API, see `Manacher.cpp`.
//
// Complexities (N = |s|):
//   - manacher:     O(N)
//   - isPalindrome: O(1)
//   - Space:        O(N)
//
// Indexing & Traps:
//   - 0-based string indices and INCLUSIVE intervals [L, R].
//   - `od[i]`: longest odd palindrome centered at `i` has length `2 * od[i] - 1`
//     (starts at `i - od[i] + 1`).
//   - `ev[i]`: longest even palindrome centered between `i` and `i + 1` has
//     length `2 * ev[i]` (starts at `i - ev[i] + 1`, left-leaning center).
//   - For even-length `isPalindrome(L, R)`, the center is `(L + R) / 2` (NOT
//     `(L + R + 1) / 2`) because `ev[i]` sits between `i` and `i + 1`.
//   - Total palindromic substrings = sum(od[i] + ev[i]) for i in [0..n-1] (`ll`).
// ============================================================================

// Problem: Compute odd and even palindrome radius arrays `od` and `ev` for `s`
//          in a single linear pass.
// Idea: Interleave `s` with '#' and boundary sentinels '^' / '$', expand around
//       centers reusing mirrored radii in [2*l - r, r], then split `p[i] / 2`
//       into `od` (even `i`) and `ev` (odd `i`).
// Traps: Sentinels '^', '#', '$' must not appear in `s` (switch `ss` to
//        `vector<int>` with -1/-2/-3 if input can contain them). `od` and `ev`
//        are cleared before filling.
// Complexity: Time O(N), Space O(N).
void manacher(const string &s, vector<int> &od, vector<int> &ev) {
    // Use vector<int> with sentinels -1/-2/-3 if input may contain '^', '#', '$'
    string ss = "^#";
    for (char c : s) {
        ss += c;
        ss += '#';
    }
    ss += '$';

    int n = (int)ss.size(), l = 0, r = 0;
    vector<int> p(n, 0);

    for (int i = 1; i < n - 1; ++i) {
        if (i < r) p[i] = min(r - i, p[l - (i - l)]);
        while (ss[i + p[i]] == ss[i - p[i]]) {
            p[i]++;
        }
        if (i + p[i] > r) {
            l = i;
            r = i + p[i];
        }
    }

    od.clear();
    ev.clear();
    // Indices in ss: 2 is first char, 3 is first separator between s[0] and s[1]
    for (int i = 2; i < n - 1; i++) {
        if (i & 1) ev.push_back(p[i] / 2);
        else od.push_back(p[i] / 2);
    }
}

// Problem: Check in O(1) whether `s[L..R]` (0-based inclusive) is a palindrome
//          using `od` and `ev` produced by `manacher`.
// Idea: Odd length uses center `mid = (L + R) / 2` in `od`; even length uses
//       left-leaning center `mid = (L + R) / 2` in `ev` (between `mid` and `mid + 1`).
// Traps: Assumes valid 0-based `0 <= L <= R < |od|`.
// Complexity: Time O(1), Space O(1).
bool isPalindrome(int L, int R, const vector<int> &od, const vector<int> &ev) {
    int len = R - L + 1;
    int mid = (L + R) / 2;
    if (len % 2 == 1) {
        return (2 * od[mid] - 1) >= len;
    } else {
        return (2 * ev[mid]) >= len;
    }
}

int main() {
    string s = "abbabba";
    int orig_n = (int)s.size();
    vector<int> od, ev;
    manacher(s, od, ev);

    ll total_palindromes = 0;
    int max_len = 0, start_idx = 0;
    for (int i = 0; i < orig_n; i++) {
        total_palindromes += od[i] + ev[i];

        int odd_len = 2 * od[i] - 1;
        if (odd_len > max_len) {
            max_len = odd_len;
            start_idx = i - od[i] + 1;
        }
        int even_len = 2 * ev[i];
        if (even_len > max_len) {
            max_len = even_len;
            start_idx = i - ev[i] + 1;
        }
    }

    string longest_palindrome = s.substr(start_idx, max_len);
    cout << "Total palindromes: " << total_palindromes << "\n";
    cout << "Longest palindrome: " << longest_palindrome << "\n";
    cout << "isPalindrome(0, 3) ['abba']: " << isPalindrome(0, 3, od, ev) << "\n";
    return 0;
}
