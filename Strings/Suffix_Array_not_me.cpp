// ============================================================================
// Suffix Array - Exhaustive Reference & Manipulation Encyclopedia
// ============================================================================
// Contents:
//   - Section 1: Exhaustive SA Manipulation & Contest Recipes
//       1. Core Definitions & Indexing Conventions
//       2. Pattern Search & Frequency via lower_bound / upper_bound (O(|P| log N))
//       3. Total Distinct Substrings & Distinct Substrings of EACH Length 1..N
//       4. Longest Repeated Substring (2 times, K times, Non-Overlapping)
//       5. K-th Distinct Substring (O(N)) & K-th With Duplicates (CF 128B, O(N log N))
//       6. LCS of 2 Strings (`a + '@' + b`, `ok1 ^ ok2`)
//       7. LCS of K Strings (Binary Search + Timer AND Sliding Window + RMQ)
//       8. Tandem Repeats / Consecutive Equal Subarrays (`get_lcp(idx, nxt) >= nxt - idx`)
//       9. Comparing Two Substrings `s[l1..r1]` vs `s[l2..r2]` in O(1)
//      10. Range-Restricted Substring Occurrences (SA Interval + 2D DS)
//      11. Minimal Cyclic Shift (Without Sentinel, Doubling `s + s`, Booth O(N))
//      12. When to Pick SA vs SAM
//   - Section 2: `struct SuffixArray` (Full Black Box with 3 Sparse Tables:
//       LCP min, SA min, SA max; BWT; Z-array; shortest period; shortest unique;
//       distinct per length; K-th distinct & non-distinct; 2-string & K-string LCS;
//       min cyclic shift)
//
// ============================================================================
// SECTION 1: EXHAUSTIVE SA MANIPULATION & CONTEST RECIPES
// ============================================================================
//
// 1. CORE DEFINITIONS & INDEXING
//    - `p[i]` (or `sa[i]`): starting index of the i-th smallest suffix.
//    - `c[i]` (or `rank[i]`): position of suffix `i` in `p` (`c[p[i]] = i`).
//    - `lcp[i] = LCP(p[i], p[i - 1])` with `lcp[0] = 0`.
//    - KEY IDENTITY: `LCP(p[l], p[r]) = min(lcp[l + 1 .. r])` for `l < r`.
//    - Sentinel convention:
//      * In `Suffix_Array.cpp` / `Suffix_Array_Multi_String.cpp` / `Suffix_Array_Int.cpp`,
//        the sentinel is STRIPPED so `p/c/lcp` have size `N` indexed `0..N-1`.
//      * In `struct SuffixArray` below (Section 2 black box), sentinel `char(0)`
//        stays at `sa[0] = orig_n`, so `n = orig_n + 1` and real suffixes are
//        at `sa[1..n-1]`.
//
// 2. PATTERN SEARCH & FREQUENCY VIA BINARY SEARCH ON `sa.p` (O(|P| log N))
//    - All suffixes starting with pattern `P` form a contiguous range `[L, R]`
//      in `sa.p`. Using `s.compare(sa.p[mid], m, P)`:
//        int m = P.size();
//        int lo = 0, hi = n - 1, L = n;
//        while (lo <= hi) {
//            int mid = (lo + hi) / 2;
//            if (s.compare(sa.p[mid], m, P) >= 0) { L = mid; hi = mid - 1; }
//            else lo = mid + 1;
//        }
//        if (L == n || s.compare(sa.p[L], m, P) != 0) -> freq = 0;
//        lo = L, hi = n - 1; int R = L;
//        while (lo <= hi) {
//            int mid = (lo + hi) / 2;
//            if (s.compare(sa.p[mid], m, P) == 0) { R = mid; lo = mid + 1; }
//            else hi = mid - 1;
//        }
//        // Frequency = R - L + 1;
//        // Earliest / latest start in S = RMQ_min(p[L..R]) / RMQ_max(p[L..R]).
//
// 3. TOTAL DISTINCT SUBSTRINGS & DISTINCT SUBSTRINGS OF EACH LENGTH 1..N
//    - Total distinct non-empty substrings (stripped `p[0..N-1]`):
//        ll total = 0;
//        for (int i = 0; i < n; i++) total += (n - sa.p[i]) - sa.lcp[i];
//      (Equivalently `1LL * n * (n + 1) / 2 - sum(sa.lcp)`.)
//    - Number of distinct substrings of EACH length `1..N` in O(N) via diff array:
//      Suffix `p[i]` introduces one new substring for every length in
//      `[lcp[i] + 1, n - p[i]]`:
//        vector<int> ans(n + 2, 0);
//        for (int i = 0; i < n; i++) {
//            ans[sa.lcp[i] + 1]++;
//            ans[n - sa.p[i] + 1]--;
//        }
//        for (int len = 1; len <= n; len++) ans[len] += ans[len - 1];
//
// 4. LONGEST REPEATED SUBSTRING
//    - Appearing >= 2 times: `max_{i=1..n-1} lcp[i]` (starts at `p[best_i]`).
//    - Appearing >= K times (overlaps allowed):
//      `max_i min(lcp[i + 1 .. i + K - 1])` via RMQ or sliding-window min in O(N).
//    - Longest NON-OVERLAPPING repeated substring:
//      Binary search `mid`; scan contiguous `lcp[i] >= mid` blocks tracking
//      `min_idx, max_idx` of `p[i]` and check `max_idx - min_idx >= mid` in O(N log N).
//
// 5. K-TH SUBSTRING (DISTINCT & WITH DUPLICATES)
//    - K-th DISTINCT (1-indexed, O(N)):
//        for (int i = 0; i < n; i++) {
//            ll add = (n - sa.p[i]) - sa.lcp[i];
//            if (k <= add) return s.substr(sa.p[i], sa.lcp[i] + k);
//            k -= add;
//        }
//    - K-th WITH DUPLICATES (lexicographical, CF 128B, O(N log N)):
//      Jump blocks of equal-frequency lengths starting from `len = lcp[i] + 1`:
//        for (int i = 0; i < n; i++) {
//            int max_len = n - sa.p[i], len = sa.lcp[i] + 1;
//            while (len <= max_len) {
//                int lo = i, hi = n - 1, far = i;
//                while (lo <= hi) {
//                    int mid = (lo + hi) / 2;
//                    if (sa.get_lcp(sa.p[i], sa.p[mid]) >= len) { far = mid; lo = mid + 1; }
//                    else hi = mid - 1;
//                }
//                ll freq = far - i + 1;
//                int cur_len = sa.get_lcp(sa.p[i], sa.p[far]); // = max_len when far == i
//                ll cnt = 1LL * (cur_len - len + 1) * freq;
//                if (k <= cnt) return s.substr(sa.p[i], len + (k - 1) / freq);
//                k -= cnt;
//                len = cur_len + 1;
//            }
//        }
//      Each suffix-LCP jump finishes at least one LCP interval -> <= 2*N binary
//      searches total -> O(N log N).
//
// 6. LCS OF 2 STRINGS (`a + '@' + b`)
//    - Concatenate `s = a + '@' + b` (`'@'` must not appear in `a` or `b`, and
//      strictly > sentinel `'$'`; or use `char(1)` with sentinel `char(0)`).
//    - Let `na = a.size()`. Scan adjacent suffixes `i = 1..n-1`:
//        bool ok1 = (sa.p[i - 1] < na);
//        bool ok2 = (sa.p[i] < na);
//        if (sa.p[i - 1] == na || sa.p[i] == na) continue; // skip '@' suffix
//        if (ok1 ^ ok2) best = max(best, sa.lcp[i]);
//
// 7. LCS OF K STRINGS (DISTINCT SEPARATORS)
//    - Concatenate with unique separators (`Suffix_Array_Multi_String.cpp` for
//      small K, `Suffix_Array_Int.cpp` for any K), tracking `id[pos] = string_id`.
//    - Method 1 (Binary Search + Timer, O(N log N)):
//      Binary search `len`; scan `i = 0..n-1`, reset `timer++; have = 0;`
//      whenever `lcp[i] < len`; if `id[p[i]]` valid and `vis[id[p[i]]] != timer`,
//      stamp `vis[id[p[i]]] = timer` and check `++have == K`.
//    - Method 2 (Sliding Window + RMQ / Monotonic Deque, O(N)):
//      Maintain two pointers `[L, R]` with `freq[id[p[r]]]` until `have == K`;
//      shrink `L` while `have == K` and maximize `RMQ_lcp(L + 1, R)`.
//
// 8. TANDEM REPEATS / CONSECUTIVE EQUAL SUBARRAYS
//    - Recipe A (Consecutive Equal Subarrays on Integer SA, e.g. bounded freq):
//      Build `SuffixArray` on integer array `a` (compressed into `1..M`).
//      For each value's sorted occurrence list `pos[v]`, for every pair
//      `(idx, nxt)` with `idx < nxt` (distance `d = nxt - idx`):
//        if (sa.get_lcp(idx, nxt) >= nxt - idx) -> [idx..nxt-1] == [nxt..nxt+d-1]!
//      To find the earliest/shortest consecutive duplicate subarray, collect all
//      valid `(len = nxt - idx, idx)` pairs and sort by `(len, idx)` (or greedy
//      keep `cur_l` advancing past deleted prefix `[cur_l..idx + len - 1]`).
//    - Recipe B (All Tandem Repeats / Squares `XX` in Any String in O(N log N)):
//      Build SA on `S` (`get_lcp`) AND SA on `reverse(S)` (`get_lcs`).
//      For each half-length `len = 1 .. N / 2`, check anchors `i = 0, len, 2*len, ...`:
//        int fwd = min(len, get_lcp(i, i + len));
//        int bwd = min(len, get_lcs(i, i + len)); // backwards match ending at i, i+len
//        if (fwd + bwd - 1 >= len):
//          every start `st` in `[i - bwd + 1, i + fwd - len]` starts a square of length `2 * len`!
//
// 9. COMPARING TWO SUBSTRINGS `s[l1..r1]` VS `s[l2..r2]` IN O(1)
//    - Let `len1 = r1 - l1 + 1`, `len2 = r2 - l2 + 1`, `L = sa.get_lcp(l1, l2)`.
//    - If `L >= min(len1, len2)`: compare `len1` vs `len2` (0 if equal).
//    - Else: compare `(unsigned char)s[l1 + L]` vs `(unsigned char)s[l2 + L]`.
//
// 10. RANGE-RESTRICTED OCCURRENCES OF `s[l..r]` INSIDE `s[a..b]`
//    - Binary search left & right from `c[l]` where `get_lcp >= r - l + 1` ->
//      contiguous SA interval `[L_sa, R_sa]` containing ALL occurrences of `s[l..r]`.
//    - Valid starts inside `s[a..b]` are `sa.p[k] in [a, b - (r - l)]` for
//      `k in [L_sa, R_sa]`: answer count / min / max in O(log N) via Persistent
//      Segment Tree, Merge Sort Tree, or Wavelet Tree over `sa.p[]`.
//
// 11. MINIMAL CYCLIC SHIFT
//    - Method A (Without Sentinel - Direct Cyclic Shift Sort):
//      Run the exact SA prefix-doubling loop WITHOUT appending `'$'` (keep
//      length `n`), because the loop ALREADY sorts cyclic shifts of `s`!
//      Answer starts at `p[0]` in O(N log N).
//    - Method B (Doubling `s + s` with Standard SA):
//      Build standard SA on `t = s + s`; take the FIRST `sa.p[i] < |s|`,
//      return `t.substr(sa.p[i], |s|)` in O(N log N).
//    - Method C (Booth / Duval Two-Pointer): O(N) time, O(1) space (see
//      `Strings_Black_Box_Solutions/Smallest Cyclic Shift.cpp`).
//
// 12. WHEN TO PICK SA VS SAM
//    - Pick SA when you need:
//      * O(1) lexicographical comparison / sorting of arbitrary substrings.
//      * Arbitrary `LCP(i, j)` RMQ, BWT, Tandem Repeats, or 2D range queries on `sa[]`.
//      * Integer arrays with large alphabet (`Suffix_Array_Int.cpp`).
//    - Pick SAM when you need:
//      * Online character appending without rebuilding.
//      * Strict O(N) distinct substrings, pattern frequency, or LCS without RMQ.
//      * DAG DP over substrings, cyclic shifts (CF 235C), or Suffix Link Tree merging.
// ============================================================================

// ============================================================================
// SECTION 2: FULL SUFFIX ARRAY BLACK BOX (3 SPARSE TABLES: LCP, SA_MIN, SA_MAX)
// ============================================================================

// Problem: Full-featured Suffix Array + Kasai LCP + 3 Sparse Tables (LCP min,
//          SA min, SA max) supporting all classic string queries in O(1)/O(log N).
// Idea: Uses `char(0)` sentinel by default (strictly < all printable ASCII),
//       builds O(N log N) radix-sort SA, O(N) Kasai LCP, and O(N log N) Sparse
//       Tables for LCP/SA range queries.
// Traps:
//   - Sentinel sits at `sa[0] = n - 1` (`orig_n = n - 1`); real suffixes are `sa[1..n-1]`.
//   - Pass `sentinel = '$'` ONLY if all string chars are > '$' and you want printable BWT.
//   - `get_pattern_bounds` returns `{-1, -1}` when pattern is empty or not found.
// Complexity: Build O(N log N), LCP/compare O(1), internal lookup O(log N),
//             external pattern search O(|P| log N), Space O(N log N).
struct SuffixArray {
    int n = 0;
    string s;
    vector<int> sa;   // sa[i] = starting index of i-th smallest suffix (sa[0] = n - 1)
    vector<int> rank; // rank[i] = position of suffix i in sa
    vector<int> lcp;  // lcp[i] = LCP(sa[i], sa[i - 1])

    vector<vector<int>> st_lcp;    // RMQ min for lcp[]
    vector<vector<int>> st_sa_min; // RMQ min for sa[] (earliest occurrence)
    vector<vector<int>> st_sa_max; // RMQ max for sa[] (latest occurrence)
    vector<int> log2_tbl;

    SuffixArray() = default;
    SuffixArray(const string &str, char sentinel = '\0') {
        s = str;
        s.push_back(sentinel);
        n = (int)s.size();
        build_sa();
        build_lcp();
        build_rmq();
    }

    // -----------------------------------------------------------------
    // 1. HELPER & COMPARISON METHODS
    // -----------------------------------------------------------------

    int get_suffix_rank(int original_index) const { return rank[original_index]; }
    int get_sa_index(int current_rank) const { return sa[current_rank]; }

    int compare_suffixes(int i, int j) const {
        if (i == j) return 0;
        return rank[i] < rank[j] ? -1 : 1;
    }

    // O(1) LCP of suffixes starting at i and j
    int get_lcp(int i, int j) const {
        if (i == j) return n - 1 - i;
        int r1 = rank[i], r2 = rank[j];
        if (r1 > r2) swap(r1, r2);
        return query_rmq_lcp(r1 + 1, r2);
    }

    // O(K) LCP of an arbitrary set of suffix start indices
    int get_lcp_multiple(const vector<int> &indices) const {
        if (indices.empty()) return 0;
        int min_r = n, max_r = -1;
        for (int idx : indices) {
            min_r = min(min_r, rank[idx]);
            max_r = max(max_r, rank[idx]);
        }
        if (min_r == max_r) return n - 1 - indices[0];
        return query_rmq_lcp(min_r + 1, max_r);
    }

    // O(1) lexicographical comparison of s[i..i+len1-1] vs s[j..j+len2-1]
    // Returns -1 if sub1 < sub2, 0 if equal, 1 if sub1 > sub2.
    int compare_substrings(int i, int len1, int j, int len2) const {
        int common_len = get_lcp(i, j);
        if (common_len >= len1 && common_len >= len2) {
            return len1 == len2 ? 0 : (len1 < len2 ? -1 : 1);
        }
        if (common_len >= len1) return -1;
        if (common_len >= len2) return 1;
        return (unsigned char)s[i + common_len] < (unsigned char)s[j + common_len] ? -1 : 1;
    }

    // O(1) equality check for two equal-length substrings
    bool are_substrings_equal(int p1, int p2, int len) const {
        if (p1 == p2) return true;
        return get_lcp(p1, p2) >= len;
    }

    // -----------------------------------------------------------------
    // 2. INTERNAL SUBSTRING QUERIES (O(log N))
    // -----------------------------------------------------------------

    // O(log N) SA interval [L, R] of s[idx .. idx + len - 1]
    pair<int, int> get_substring_bounds(int idx, int len) const {
        if (len == 0) return {1, n - 1};
        int rnk = rank[idx];
        int L = rnk, R = rnk;

        int l = 1, r = rnk;
        while (l <= r) {
            int mid = l + (r - l) / 2;
            if (mid == rnk || query_rmq_lcp(mid + 1, rnk) >= len) {
                L = mid;
                r = mid - 1;
            } else {
                l = mid + 1;
            }
        }

        l = rnk, r = n - 1;
        while (l <= r) {
            int mid = l + (r - l) / 2;
            if (mid == rnk || query_rmq_lcp(rnk + 1, mid) >= len) {
                R = mid;
                l = mid + 1;
            } else {
                r = mid - 1;
            }
        }
        return {L, R};
    }

    int count_substring_occurrences(int idx, int len) const {
        pair<int, int> bounds = get_substring_bounds(idx, len);
        return bounds.second - bounds.first + 1;
    }

    int first_occurrence_of_substring(int idx, int len) const {
        pair<int, int> bounds = get_substring_bounds(idx, len);
        return query_rmq_sa_min(bounds.first, bounds.second);
    }

    int last_occurrence_of_substring(int idx, int len) const {
        pair<int, int> bounds = get_substring_bounds(idx, len);
        return query_rmq_sa_max(bounds.first, bounds.second);
    }

    // -----------------------------------------------------------------
    // 3. STRING CHARACTERISTICS & EXTRACTION
    // -----------------------------------------------------------------

    // O(N): 1-indexed K-th lexicographically smallest DISTINCT substring
    string kth_distinct_substring(ll k) const {
        if (k <= 0) return "";
        for (int i = 1; i < n; i++) {
            ll num_new = (n - 1 - sa[i]) - lcp[i];
            if (k <= num_new) return s.substr(sa[i], lcp[i] + (int)k);
            k -= num_new;
        }
        return "";
    }

    // O(N log N): 1-indexed K-th lexicographically smallest NON-DISTINCT substring (CF 128B)
    string kth_non_distinct_substring(ll k) const {
        int orig_n = n - 1;
        if (k <= 0 || k > 1LL * orig_n * (orig_n + 1) / 2) return "";
        for (int i = 1; i < n; i++) {
            int max_len = orig_n - sa[i];
            int len = lcp[i] + 1;
            while (len <= max_len) {
                int lo = i, hi = n - 1, far = i;
                while (lo <= hi) {
                    int mid = lo + (hi - lo) / 2;
                    if (mid == i || query_rmq_lcp(i + 1, mid) >= len) {
                        far = mid;
                        lo = mid + 1;
                    } else {
                        hi = mid - 1;
                    }
                }
                ll freq = far - i + 1;
                int cur_len = (far == i ? max_len : query_rmq_lcp(i + 1, far));
                ll block = 1LL * (cur_len - len + 1) * freq;
                if (k <= block) return s.substr(sa[i], len + (int)((k - 1) / freq));
                k -= block;
                len = cur_len + 1;
            }
        }
        return "";
    }

    ll count_distinct_substrings() const {
        ll orig_n = n - 1;
        ll total = orig_n * (orig_n + 1) / 2;
        ll repeated = 0;
        for (int val : lcp) repeated += val;
        return total - repeated;
    }

    // O(N): ans[L] = number of distinct substrings of exact length L (1..orig_n)
    vector<int> distinct_substrings_per_length() const {
        int orig_n = n - 1;
        vector<int> ans(orig_n + 2, 0);
        for (int i = 1; i < n; i++) {
            int lo = lcp[i] + 1;
            int hi = orig_n - sa[i];
            if (lo <= hi) {
                ans[lo]++;
                ans[hi + 1]--;
            }
        }
        for (int L = 1; L <= orig_n; L++) ans[L] += ans[L - 1];
        ans.resize(orig_n + 1);
        return ans;
    }

    int count_distinct_substrings_of_length(int len) const {
        if (len <= 0 || len >= n) return 0;
        int count = 0;
        for (int i = 1; i < n; i++) {
            if (n - 1 - sa[i] >= len && lcp[i] < len) count++;
        }
        return count;
    }

    // Shortest exact repeating period of the string (e.g. "ababab" -> 2)
    int shortest_period() const {
        int orig_n = n - 1;
        if (orig_n == 0) return 0;
        for (int p = 1; p < orig_n; p++) {
            if (orig_n % p == 0 && get_lcp(0, p) == orig_n - p) return p;
        }
        return orig_n;
    }

    // O(N): Z-array computed natively from SA RMQ
    vector<int> get_z_array() const {
        vector<int> z(n - 1, 0);
        for (int i = 1; i < n - 1; i++) z[i] = get_lcp(0, i);
        return z;
    }

    // O(N): Burrows-Wheeler Transform (length n, includes sentinel)
    string get_bwt() const {
        string bwt;
        bwt.reserve(n);
        for (int i = 0; i < n; i++) {
            bwt.push_back((sa[i] == 0) ? s[n - 1] : s[sa[i] - 1]);
        }
        return bwt;
    }

    // -----------------------------------------------------------------
    // 4. REPEATED & UNIQUE SUBSTRINGS
    // -----------------------------------------------------------------

    string longest_repeated_substring() const {
        return longest_repeated_substring_k_times(2);
    }

    // O(N): longest substring appearing at least K times (overlaps allowed)
    string longest_repeated_substring_k_times(int k) const {
        if (k <= 1) return s.substr(0, n - 1);
        if (k > n - 1) return "";
        int max_len = 0, best_idx = 0;
        for (int i = 1; i + k - 1 < n; i++) {
            int cur_lcp = query_rmq_lcp(i + 1, i + k - 1);
            if (cur_lcp > max_len) {
                max_len = cur_lcp;
                best_idx = sa[i];
            }
        }
        return max_len > 0 ? s.substr(best_idx, max_len) : "";
    }

    // O(N log N): longest repeated substring that does NOT overlap itself
    string longest_non_overlapping_repeated_substring() const {
        int l = 1, r = (n - 1) / 2;
        int best_len = 0, best_idx = -1;
        while (l <= r) {
            int mid = l + (r - l) / 2;
            bool found = false;
            int cand_idx = -1;
            int min_idx = sa[1], max_idx = sa[1];
            for (int i = 2; i < n; i++) {
                if (lcp[i] < mid) {
                    min_idx = max_idx = sa[i];
                } else {
                    min_idx = min(min_idx, sa[i]);
                    max_idx = max(max_idx, sa[i]);
                    if (max_idx - min_idx >= mid) {
                        found = true;
                        cand_idx = min_idx;
                        break;
                    }
                }
            }
            if (found) {
                best_len = mid;
                best_idx = cand_idx;
                l = mid + 1;
            } else {
                r = mid - 1;
            }
        }
        return best_idx == -1 ? "" : s.substr(best_idx, best_len);
    }

    // O(N): shortest substring appearing EXACTLY ONCE
    string shortest_unique_substring() const {
        int min_len = n + 1, best_idx = -1;
        for (int i = 1; i < n; i++) {
            int max_adj_lcp = 0;
            if (i > 1) max_adj_lcp = max(max_adj_lcp, lcp[i]);
            if (i < n - 1) max_adj_lcp = max(max_adj_lcp, lcp[i + 1]);
            int len_needed = max_adj_lcp + 1;
            if (len_needed < min_len && sa[i] + len_needed <= n - 1) {
                min_len = len_needed;
                best_idx = sa[i];
            }
        }
        return best_idx != -1 ? s.substr(best_idx, min_len) : "";
    }

    // -----------------------------------------------------------------
    // 5. EXTERNAL PATTERN MATCHING ENGINE (O(|P| log N))
    // -----------------------------------------------------------------

    pair<int, int> get_pattern_bounds(const string &p) const {
        int m = (int)p.size();
        if (m == 0 || m >= n) return {-1, -1};

        int l = 1, r = n - 1, lower = n;
        while (l <= r) {
            int mid = l + (r - l) / 2;
            if (s.compare(sa[mid], m, p) >= 0) {
                lower = mid;
                r = mid - 1;
            } else {
                l = mid + 1;
            }
        }
        if (lower == n || s.compare(sa[lower], m, p) != 0) return {-1, -1};

        l = lower, r = n - 1;
        int upper = lower;
        while (l <= r) {
            int mid = l + (r - l) / 2;
            if (s.compare(sa[mid], m, p) == 0) {
                upper = mid;
                l = mid + 1;
            } else {
                r = mid - 1;
            }
        }
        return {lower, upper};
    }

    bool contains(const string &p) const {
        return get_pattern_bounds(p).first != -1;
    }

    int count_occurrences(const string &p) const {
        pair<int, int> bounds = get_pattern_bounds(p);
        if (bounds.first == -1) return 0;
        return bounds.second - bounds.first + 1;
    }

    vector<int> find_all_occurrences(const string &p) const {
        pair<int, int> bounds = get_pattern_bounds(p);
        if (bounds.first == -1) return {};
        vector<int> occurrences;
        for (int i = bounds.first; i <= bounds.second; i++) occurrences.push_back(sa[i]);
        return occurrences; // Note: ordered by suffix rank, not index
    }

    int first_occurrence(const string &p) const {
        pair<int, int> bounds = get_pattern_bounds(p);
        if (bounds.first == -1) return -1;
        return query_rmq_sa_min(bounds.first, bounds.second);
    }

    int last_occurrence(const string &p) const {
        pair<int, int> bounds = get_pattern_bounds(p);
        if (bounds.first == -1) return -1;
        return query_rmq_sa_max(bounds.first, bounds.second);
    }

    // -----------------------------------------------------------------
    // 6. STATIC UTILITIES (2-STRING LCS, K-STRING LCS, MIN CYCLIC SHIFT)
    // -----------------------------------------------------------------

    // O((|s1| + |s2|) log(|s1| + |s2|)): uses char(1) delimiter + char(0) sentinel
    static string longest_common_substring(const string &s1, const string &s2) {
        if (s1.empty() || s2.empty()) return "";
        string text = s1 + char(1) + s2;
        SuffixArray sa_obj(text, '\0');
        int max_len = 0, best_idx = -1;
        int len1 = (int)s1.size();

        for (int i = 2; i < sa_obj.n; i++) {
            int idx1 = sa_obj.sa[i - 1];
            int idx2 = sa_obj.sa[i];
            bool is_s1_prev = (idx1 < len1);
            bool is_s2_prev = (idx1 > len1);
            bool is_s1_curr = (idx2 < len1);
            bool is_s2_curr = (idx2 > len1);
            if ((is_s1_prev && is_s2_curr) || (is_s2_prev && is_s1_curr)) {
                if (sa_obj.lcp[i] > max_len) {
                    max_len = sa_obj.lcp[i];
                    best_idx = sa_obj.sa[i];
                }
            }
        }
        return max_len == 0 ? "" : text.substr(best_idx, max_len);
    }

    // O(N log N): Longest Common Substring of K strings via integer SA + BS + timer
    static string longest_common_substring_k(const vector<string> &strs) {
        int K = (int)strs.size();
        if (K == 0) return "";
        if (K == 1) return strs[0];
        int min_len = (int)strs[0].size();
        for (int i = 0; i < K; i++) min_len = min(min_len, (int)strs[i].size());
        if (min_len == 0) return "";

        vector<int> v, sid;
        int offset = K + 2;
        for (int id = 0; id < K; id++) {
            for (char ch : strs[id]) {
                v.push_back((unsigned char)ch + offset);
                sid.push_back(id);
            }
            v.push_back(id + 1);
            sid.push_back(-1);
        }
        int sz = (int)v.size() + 1;
        v.push_back(0);
        sid.push_back(-1);

        int alpha = offset + 256;
        vector<int> p(sz), c(sz), cnt(max(alpha, sz), 0);
        for (int i = 0; i < sz; i++) cnt[v[i]]++;
        for (int i = 1; i < alpha; i++) cnt[i] += cnt[i - 1];
        for (int i = 0; i < sz; i++) p[--cnt[v[i]]] = i;
        c[p[0]] = 0;
        int classes = 1;
        for (int i = 1; i < sz; i++) {
            if (v[p[i]] != v[p[i - 1]]) classes++;
            c[p[i]] = classes - 1;
        }
        vector<int> pn(sz), cn(sz);
        for (int h = 0; (1 << h) < sz && classes < sz; h++) {
            for (int i = 0; i < sz; i++) {
                pn[i] = p[i] - (1 << h);
                if (pn[i] < 0) pn[i] += sz;
            }
            fill(cnt.begin(), cnt.begin() + classes, 0);
            for (int i = 0; i < sz; i++) cnt[c[pn[i]]]++;
            for (int i = 1; i < classes; i++) cnt[i] += cnt[i - 1];
            for (int i = sz - 1; i >= 0; i--) p[--cnt[c[pn[i]]]] = pn[i];
            cn[p[0]] = 0;
            classes = 1;
            for (int i = 1; i < sz; i++) {
                pair<int, int> cur = {c[p[i]], c[(p[i] + (1 << h)) % sz]};
                pair<int, int> prev = {c[p[i - 1]], c[(p[i - 1] + (1 << h)) % sz]};
                if (cur != prev) classes++;
                cn[p[i]] = classes - 1;
            }
            c.swap(cn);
        }

        vector<int> lc(sz, 0);
        int kk = 0;
        for (int i = 0; i < sz - 1; i++) {
            int r = c[i];
            if (r == 0) {
                kk = 0;
                continue;
            }
            int j = p[r - 1];
            while (i + kk < sz && j + kk < sz && v[i + kk] == v[j + kk]) kk++;
            lc[r] = kk;
            if (kk) kk--;
        }

        vector<int> seen(K, 0);
        int timer = 0, lo = 1, hi = min_len, best_len = 0, best_pos = -1;
        while (lo <= hi) {
            int mid = lo + (hi - lo) / 2;
            int found_pos = -1, have = 0;
            timer++;
            for (int i = 1; i < sz; i++) {
                if (lc[i] < mid) {
                    timer++;
                    have = 0;
                }
                int id = sid[p[i]];
                if (id != -1 && seen[id] != timer) {
                    seen[id] = timer;
                    have++;
                    if (have == K) {
                        found_pos = p[i];
                        break;
                    }
                }
            }
            if (found_pos != -1) {
                best_len = mid;
                best_pos = found_pos;
                lo = mid + 1;
            } else {
                hi = mid - 1;
            }
        }
        if (best_pos == -1) return "";
        string res;
        res.reserve(best_len);
        for (int i = 0; i < best_len; i++) res.push_back((char)(v[best_pos + i] - offset));
        return res;
    }

    // O(N log N): lexicographically minimal cyclic rotation
    static string min_cyclic_shift(const string &str) {
        if (str.empty()) return "";
        string text = str + str;
        SuffixArray sa_obj(text, '\0');
        int len = (int)str.size();
        for (int i = 1; i < sa_obj.n; i++) {
            if (sa_obj.sa[i] < len) return text.substr(sa_obj.sa[i], len);
        }
        return str;
    }

private:
    void build_sa() {
        sa.assign(n, 0);
        rank.assign(n, 0);
        vector<int> cnt(max(256, n), 0);
        vector<int> p_next(n), c_next(n);

        for (int i = 0; i < n; i++) cnt[(unsigned char)s[i]]++;
        for (int i = 1; i < 256; i++) cnt[i] += cnt[i - 1];
        for (int i = 0; i < n; i++) sa[--cnt[(unsigned char)s[i]]] = i;

        rank[sa[0]] = 0;
        int classes = 1;
        for (int i = 1; i < n; i++) {
            if (s[sa[i]] != s[sa[i - 1]]) classes++;
            rank[sa[i]] = classes - 1;
        }

        for (int k = 0; (1 << k) < n && classes < n; k++) {
            for (int i = 0; i < n; i++) {
                p_next[i] = sa[i] - (1 << k);
                if (p_next[i] < 0) p_next[i] += n;
            }
            fill(cnt.begin(), cnt.begin() + classes, 0);
            for (int i = 0; i < n; i++) cnt[rank[p_next[i]]]++;
            for (int i = 1; i < classes; i++) cnt[i] += cnt[i - 1];
            for (int i = n - 1; i >= 0; i--) sa[--cnt[rank[p_next[i]]]] = p_next[i];

            c_next[sa[0]] = 0;
            classes = 1;
            for (int i = 1; i < n; i++) {
                pair<int, int> cur = {rank[sa[i]], rank[(sa[i] + (1 << k)) % n]};
                pair<int, int> prev = {rank[sa[i - 1]], rank[(sa[i - 1] + (1 << k)) % n]};
                if (cur != prev) classes++;
                c_next[sa[i]] = classes - 1;
            }
            rank.swap(c_next);
        }
    }

    void build_lcp() {
        lcp.assign(n, 0);
        int k = 0;
        for (int i = 0; i < n - 1; i++) {
            int pi = rank[i];
            if (pi == 0) {
                k = 0;
                continue;
            }
            int j = sa[pi - 1];
            while (i + k < n && j + k < n && s[i + k] == s[j + k]) k++;
            lcp[pi] = k;
            if (k > 0) k--;
        }
    }

    void build_rmq() {
        log2_tbl.assign(n + 1, 0);
        for (int i = 2; i <= n; i++) log2_tbl[i] = log2_tbl[i / 2] + 1;

        int K = log2_tbl[n] + 1;
        st_lcp.assign(K, vector<int>(n));
        st_sa_min.assign(K, vector<int>(n));
        st_sa_max.assign(K, vector<int>(n));

        for (int i = 0; i < n; i++) {
            st_lcp[0][i] = lcp[i];
            st_sa_min[0][i] = sa[i];
            st_sa_max[0][i] = sa[i];
        }

        for (int i = 1; i < K; i++) {
            for (int j = 0; j + (1 << i) <= n; j++) {
                st_lcp[i][j] = min(st_lcp[i - 1][j], st_lcp[i - 1][j + (1 << (i - 1))]);
                st_sa_min[i][j] = min(st_sa_min[i - 1][j], st_sa_min[i - 1][j + (1 << (i - 1))]);
                st_sa_max[i][j] = max(st_sa_max[i - 1][j], st_sa_max[i - 1][j + (1 << (i - 1))]);
            }
        }
    }

    int query_rmq_lcp(int L, int R) const {
        if (L > R) return 0;
        int i = log2_tbl[R - L + 1];
        return min(st_lcp[i][L], st_lcp[i][R - (1 << i) + 1]);
    }

    int query_rmq_sa_min(int L, int R) const {
        if (L > R) return n;
        int i = log2_tbl[R - L + 1];
        return min(st_sa_min[i][L], st_sa_min[i][R - (1 << i) + 1]);
    }

    int query_rmq_sa_max(int L, int R) const {
        if (L > R) return -1;
        int i = log2_tbl[R - L + 1];
        return max(st_sa_max[i][L], st_sa_max[i][R - (1 << i) + 1]);
    }
};
// ==========================================================================
// [EXTRA] 5 HIGH-VALUE SA ADD-ONS & TRAPS (Sentinel at sa[0], orig_n = n-1)
// ==========================================================================

// 1. SUM OF LENGTHS OF ALL DISTINCT SUBSTRINGS -- O(N)
long long sum_distinct_substring_lengths(const SuffixArray &sa) {
    int orig_n = sa.n - 1;
    long long ans = 0;
    for (int i = 1; i < sa.n; ++i) {
        long long len = orig_n - sa.sa[i], l = sa.lcp[i];
        ans += len * (len + 1) / 2 - l * (l + 1) / 2;
    }
    return ans;
}

// 2. MONOTONIC STACK ON `lcp[2..n-1]` (LCP HISTOGRAM / ALL-PAIRS LCP) -- O(N)
// For each i in [2..n-1]:
//   L[i] = nearest < i (down to 1) with lcp[L[i]] <  lcp[i] (strict `<`)
//   R[i] = nearest > i (up to n)   with lcp[R[i]] <= lcp[i] (`<=` breaks ties)
//   -> Suffixes in sa[L[i] .. R[i]-1] share prefix of length lcp[i]
//      (count `occ = R[i] - L[i]`).
//   -> Exact # of suffix pairs whose min-LCP is lcp[i]: (i - L[i]) * (R[i] - i).
// KILLER IDENTITIES:
//   - Sum of LCP over all suffix pairs: sum_{i=2..n-1} lcp[i]*(i-L[i])*(R[i]-i)
//   - CF 123D (sum_{distinct t} occ(t)*(occ(t)+1)/2):
//       = orig_n * (orig_n + 1) / 2 + sum_all_pairs_lcp!
//   - Max `occ * len` (or weighted max over range [L[i], R[i]-1] via RMQ):
//       check `1LL * sa.lcp[i] * (R[i] - L[i])` for all i, plus single occ `orig_n`.
long long sum_all_pairs_lcp(const SuffixArray &sa) {
    int n = sa.n; // real LCPs are lcp[2..n-1], lcp[1] == 0 acts as barrier
    vector<int> L(n), R(n), st;
    for (int i = 2; i < n; ++i) {
        while (!st.empty() && sa.lcp[st.back()] >= sa.lcp[i]) st.pop_back();
        L[i] = st.empty() ? 1 : st.back();
        st.push_back(i);
    }
    st.clear();
    for (int i = n - 1; i >= 2; --i) {
        while (!st.empty() && sa.lcp[st.back()] > sa.lcp[i]) st.pop_back();
        R[i] = st.empty() ? n : st.back();
        st.push_back(i);
    }
    long long total = 0;
    for (int i = 2; i < n; ++i)
        total += 1LL * sa.lcp[i] * (i - L[i]) * (R[i] - i);
    return total;
}

// 3. DSU IN DECREASING LCP ORDER (NOI Savoury / Exact-LCP Pairs) -- O(N log N)
// Sort indices i in [2..n-1] by `lcp[i]` DESCENDING (or bucket sort in O(N)).
// Unite rank `i - 1` and `i` in DSU (tracking sz, min_w, max_w, min_sa, max_sa):
//   - Merging components A and B at `L = lcp[i]` creates `1LL * sz[A] * sz[B]`
//     new suffix pairs with EXACT `LCP == L`.
//   - Max weight product (handles negatives!):
//     `best[L] = max({best[L], mx[A]*mx[B], mn[A]*mn[B]})`.
//   - After loop, suffix-sum `pairs[L]` and suffix-max `best[L]` from `orig_n`
//     down to `0` to get answers for ALL `LCP >= L` simultaneously!

// 4. FUZZY / APPROXIMATE MATCHING: LCE WITH <= K MISMATCHES -- O(K) PER QUERY
// Checks if s[i .. i+len-1] and s[j .. j+len-1] differ in at most `k` chars.
// (Works for comparing pattern P against text T by building SA on `T + '#' + P`.)
bool match_k_mismatches(const SuffixArray &sa, int i, int j, int len, int k) {
    int matched = 0;
    while (matched < len) {
        matched += sa.get_lcp(i + matched, j + matched);
        if (matched >= len) return true;
        if (k-- == 0) return false;
        matched++; // skip 1 mismatch
    }
    return true;
}

// 5. PALINDROME RADIUS QUERIES VIA SA ON `S + '#' + rev(S)` -- O(1)
// Let `orig_n = |S|`, build SA on `T = S + '#' + reverse(S)` (len = 2*orig_n+1):
//   - Odd palindrome centered at i (0..orig_n-1):
//       r = sa.get_lcp(i, 2 * orig_n - i);           // max len = 2 * r - 1
//   - Even palindrome centered between i-1 and i (1..orig_n-1):
//       r = sa.get_lcp(i, 2 * orig_n - i + 1);       // max len = 2 * r
//
// EXTRA TRAPS TO REMEMBER:
//  - RAM TRAP: 3 Sparse Tables (st_lcp, st_sa_min, st_sa_max) = 3*N*LOG*4B
//    (~120 MB at N=5e5; 240 MB MLE under `#define int ll`!). Delete st_sa_min
//    and st_sa_max if you don't need first/last_occurrence!
//  - SORTING ARBITRARY SUBSTRINGS: pass `sa.compare_substrings(l1, len1, l2,
//    len2) < 0` directly to `std::sort` -> sorts M substrings in O(M log M).