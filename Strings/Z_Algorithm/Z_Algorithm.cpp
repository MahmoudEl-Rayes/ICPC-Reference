// ============================================================================
// Z-Algorithm & Core String Toolkit
// ============================================================================
// When to use:
//   - Compute `z[i]` = LCP(s[0..n-1], s[i..n-1]) for every index `i` in O(N).
//   - Pattern matching via `P + '#' + T`: match at `i > |P|` iff `z[i] == |P|`.
//   - Exact string compression / periodicity (A^k): `n % L == 0 && z[L] == n - L`.
//   - Exact prefix length starting at `i` in O(1) (unlike KMP `pi`, which tracks
//     longest prefix ending at `i`).
//   - Prefix occurrence counts via frequency array + suffix sum in O(N).
//
// Complexities (N = |s|):
//   - z_function:             O(N)
//   - shortest_string_period: O(N)
//   - prefix_frequencies:     O(N)
//   - Space:                  O(N)
//
// Indexing & Traps:
//   - `z[0]` is left as `0` by convention (loop starts at `i = 1`). When
//     counting prefix occurrences or querying index 0, account for `i = 0`
//     manually (add +1 to every prefix length, or set `z[0] = n`).
//   - Separator '#' in `P + '#' + T` must NEVER appear in P or T.
//   - `prefix_frequencies` returns 1-based `freq[len]` for `len` in [1..n].
// ============================================================================

// Problem: Compute the Z-array `z` where `z[i]` is the length of the longest
//          common prefix between `s[0..n-1]` and the suffix `s[i..n-1]`.
// Idea: Maintain the rightmost matched Z-box `[l, r)` where `s[l..r-1] ==
//       s[0..r-l-1]`. For `i < r`, initialize `z[i] = min(r - i, z[i - l])`
//       from the mirrored prefix position, then extend greedily and update `[l, r)`.
// Traps: `z[0]` stays `0` (not `n`). Returns empty vector if `s` is empty.
// Complexity: Time O(N), Space O(N).
vector<int> z_function(const string &s) {
    int n = (int)s.size();
    vector<int> z(n, 0);
    int l = 0, r = 0;

    for (int i = 1; i < n; ++i) {
        if (i < r) {
            z[i] = min(r - i, z[i - l]);
        }
        while (i + z[i] < n && s[z[i]] == s[i + z[i]]) {
            z[i]++;
        }
        if (i + z[i] > r) {
            l = i;
            r = i + z[i];
        }
    }
    return z;
}

// Problem: Find the length of the shortest repeating unit `A` such that
//          `s = A^k` (exact full compression, e.g., "ababab" -> 2).
// Idea: `s` has exact period `i` iff `i` divides `n` and the suffix `s[i..n-1]`
//       matches the prefix `s[0..n-i-1]` completely (`z[i] == n - i`). The
//       first such `i` is the minimal period (repetition count is `n / i`).
// Traps: Returns `0` for empty string, and `n` if `s` cannot be compressed.
// Complexity: Time O(N), Space O(N).
int shortest_string_period(const string &s) {
    vector<int> z = z_function(s);
    int n = (int)s.size();
    int min_period = n; // Default: the string cannot be compressed

    for (int i = 1; i < n; ++i) {
        // Remaining suffix must match prefix completely, and period i must divide n
        if (z[i] == n - i && n % i == 0) {
            min_period = i;
            break;
        }
    }
    return min_period;
}

// Problem: Count how many times every prefix `s[0..len-1]` appears as a
//          substring anywhere in `s` (returns 1-based `freq[len]` for [1..n]).
// Idea: A match `z[i] = L` implies every prefix of length `1..L` occurs at `i`.
//       Increment `freq[z[i]]` for each `i >= 1`, run a suffix sum from `n - 1`
//       down to `1`, then add 1 to all `len` in `[1..n]` for index 0 itself.
// Traps: Index 0 is skipped by `z_function` (`z[0] = 0`), so the final `+1`
//        pass is mandatory. `freq[0]` is unused scratch space.
// Complexity: Time O(N), Space O(N).
vector<int> prefix_frequencies(const string &s) {
    int n = (int)s.size();
    vector<int> z = z_function(s);
    vector<int> freq(n + 1, 0);

    // 1. Mark the maximum matched prefix length starting at each index i >= 1
    for (int i = 1; i < n; i++) {
        freq[z[i]]++;
    }

    // 2. Suffix sum: a match of length L also counts for lengths 1..L-1
    for (int len = n - 1; len >= 1; --len) {
        freq[len] += freq[len + 1];
    }

    // 3. Account for the original prefix itself starting at index 0
    for (int len = 1; len <= n; ++len) {
        freq[len]++;
    }

    return freq;
}

int main() {
    string s = "ababab";
    vector<int> z = z_function(s);
    cout << "Z-array of " << s << ":";
    for (int v : z) cout << " " << v;
    cout << "\n";

    int period = shortest_string_period(s);
    cout << "Shortest period: " << period << " (repetitions: " << ((int)s.size() / period) << ")\n";

    vector<int> freq = prefix_frequencies("ababa");
    cout << "Prefix frequencies of ababa:";
    for (int len = 1; len <= 5; len++) cout << " [" << len << "]=" << freq[len];
    cout << "\n";
    return 0;
}
