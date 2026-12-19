// Range Minimum Cyclic Shift (Significant Suffixes Segment Tree + String Hashing)
//
// Problem:
// Given string S and Q queries (L, R), find the starting index of the
// lexicographically smallest cyclic shift of substring S[L..R].
//
// Idea:
// 1. Hashing + Binary Search computes LCP and compares any two substrings in O(log N).
// 2. Significant Suffixes Segment Tree: each node [l, r] stores O(log(r - l))
//    candidate starting indices.
// 3. Query: collect candidates from O(log N) covering nodes (~log^2 N total)
//    and compare their cyclic shifts in O(log N) each to pick the minimum.
//
// Complexity:
// - Build: O(N log^2 N)
// - Query: O(log^3 N) per query

    struct HashSegTree {
        // ASSUMPTION: You have a working Hash struct with get_hash(L, R)
        // and a function get_lcp(i, j, max_len) that binary searches the hash
        // to find the Longest Common Prefix length between S[i...] and S[j...].

        int n;
        string s;
        vector<vector<int>> tree;

        HashSegTree(const string& str) {
            s = str;
            n = s.size();
            tree.assign(4 * n, vector<int>());
            build(1, 0, n - 1);
        }

        // Compare two suffixes of S[l...r] to filter out bad candidates
        bool is_better_suffix(int i, int j, int r) {
            int len = min(r - i + 1, r - j + 1);
            int lcp = get_lcp(i, j, len);

            if (lcp == len) {
                // If one is a prefix of the other, BOTH might still be viable
                // depending on what gets appended later. Keep the shorter one.
                return i > j;
            }
            // If they differ, keep the lexicographically smaller one
            return s[i + lcp] < s[j + lcp];
        }

        // Merges candidates from left child and right child, reducing them to O(log N)
        vector<int> merge_candidates(const vector<int>& left, const vector<int>& right, int r) {
            vector<int> res;
            // 1. Add all right candidates
            for (int idx : right) res.push_back(idx);

            // 2. Add left candidates, filtering them against the best right candidates
            for (int idx : left) {
                while (!res.empty()) {
                    int best_so_far = res.back();
                    if (is_better_suffix(idx, best_so_far, r)) {
                        // The left candidate strictly beats the right candidate
                        res.pop_back();
                    } else {
                        break;
                    }
                }
                res.push_back(idx);
            }
            return res;
        }

        void build(int node, int lx, int rx) {
            if (lx == rx) {
                tree[node].push_back(lx);
                return;
            }
            int mid = lx + (rx - lx) / 2;
            build(2 * node, lx, mid);
            build(2 * node + 1, mid + 1, rx);

            tree[node] = merge_candidates(tree[2 * node], tree[2 * node + 1], rx);
        }

        // Collect all candidates from the valid SegTree nodes covering [L, R]
        void collect_candidates(int l, int r, int node, int lx, int rx, vector<int>& candidates) {
            if (lx > r || rx < l) return;
            if (l <= lx && rx <= r) {
                for (int c : tree[node]) candidates.push_back(c);
                return;
            }
            int mid = lx + (rx - lx) / 2;
            collect_candidates(l, r, 2 * node, lx, mid, candidates);
            collect_candidates(l, r, 2 * node + 1, mid + 1, rx, candidates);
        }

        // Simulates comparing two cyclic shifts of the range [L, R]
        bool compare_cyclic(int i, int j, int L, int R) {
            int len = R - L + 1;

            // Part 1: Compare from the candidate start to the end of the range
            int lcp1 = get_lcp(i, j, min(R - i + 1, R - j + 1));

            if (lcp1 < min(R - i + 1, R - j + 1)) {
                return s[i + lcp1] < s[j + lcp1];
            }

            // Part 2: If we hit the boundary R, wrap around to L
            // (Add wrapped LCP branching here using get_lcp.)

            return false; // Replace with wrapped LCP logic
        }

        // Range minimum cyclic shift query
        int get_min_cyclic_shift(int L, int R) {
            vector<int> candidates;
            collect_candidates(L, R, 1, 0, n - 1, candidates);

            int best_start = candidates[0];
            for (int i = 1; i < candidates.size(); i++) {
                if (compare_cyclic(candidates[i], best_start, L, R)) {
                    best_start = candidates[i];
                }
            }
            return best_start;
        }
    };
