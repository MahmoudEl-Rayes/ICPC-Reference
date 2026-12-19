// Suffix Array: Number of Distinct Substrings (Suffix Array + LCP)
//
// Idea:
// Each suffix p[i] introduces (N - p[i]) prefixes.
// Any prefix shared with p[i - 1] was already counted, and there are lcp[i]
// such shared prefixes. Thus p[i] contributes (N - p[i]) - lcp[i] new substrings.
//
// Parameters:
// - p: Suffix Array (0-based starting indices of sorted suffixes)
// - lcp: LCP array where lcp[i] is LCP of p[i] and p[i - 1]
// - n: length of the original string
// Returns total number of distinct substrings.
//
// Complexity:
// - Time: O(N) (assuming SA and LCP are already built)
// - Space: O(1) auxiliary

    long long count_distinct_substrings_SA(const vector<int>& p, const vector<int>& lcp, int n) {
        long long distinct_count = 0;

        // Loop through all suffixes in lexicographical order
        for (int i = 0; i < n; i++) {
            int suffix_length = n - p[i];

            // For the first suffix, lcp is conceptually 0
            int shared_with_previous = (i == 0) ? 0 : lcp[i];

            distinct_count += (suffix_length - shared_with_previous);
        }

        return distinct_count;
    }
