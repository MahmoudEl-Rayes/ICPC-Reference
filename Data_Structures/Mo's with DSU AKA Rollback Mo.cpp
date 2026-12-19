// Mo's Algorithm with Rollback (No Deletion Mo's)
// Solves offline range queries where adding elements is fast O(1),
// but removing elements is strictly hard or impossible (e.g., maintaining Max/Min, DSU).
//
// --- MO'S ROLLBACK CHEAT SHEET ---
// 1. The Core Idea (The Simulation):
//    - Queries are grouped by blocks based on their Left (L) boundaries.
//    - For each block, the Right pointer (R_ptr) strictly INCREASES across all queries.
//    - The Left pointer (L_ptr) resets to the block's right boundary for EACH query,
//      moves left to satisfy the query, and then ROLLS BACK its changes.
// 2. What to Manipulate:
//    - Global State: Data structures tracking the answer (e.g., first/last occurrences, DSU).
//    - Add Logic: Updating the state and current answer.
//    - Rollback Logic: Using the 'history' vectors to undo changes strictly for L_ptr.
//
// --- CRITICAL TRAPS ---
// 1. Sorting Invariant:
//    - Inside the same block, queries MUST be sorted in strictly ASCENDING order of R.
//      (Unlike standard Mo's Even/Odd optimization, do NOT alternate sorting directions).
// 2. Small Queries (Case A):
//    - Queries that fit entirely inside a single block MUST be processed separately
//      (brute force) because the R_ptr strictly starts at the end of the block.
// 3. Clearing History:
//    - The history_R MUST be completely cleared at the end of every block to
//      start fresh for the next block.
//
// Time Complexities:
// - Sorting Queries: O(Q log Q)
// - Pointer Movements: O(N sqrt(Q))
// - Overall Time: O(N sqrt(Q) * Update Cost)
//
// Space Complexity: O(N + Q)
//
// Usage:
// - Edit the "1. PROBLEM SPECIFIC STATE" section.
// - Edit the `temp_ans = max(...)` lines with your problem's specific Add logic.
// - Edit the Undo logic inside the `for (int val : history_L)` loop.

#include <bits/stdc++.h>
using namespace std;

const int SQ = 350; // Dynamic SQ (n / sqrt(q)) is better, but constant is easier here

struct Query {
    int l, r, id;
    bool operator<(const Query &b) const {
        if (l / SQ != b.l / SQ) return l / SQ < b.l / SQ;
        return r < b.r; // Always ascending for Rollback Mo
    }
};

const int MAXN = 1e5 + 5;
// ==========================================
// 1. PROBLEM SPECIFIC STATE (Edit this)
// Current logic: Max distance between two equal elements
// ==========================================
int first_occ[MAXN], last_occ[MAXN], first_brute[MAXN];
int a[MAXN];

void solve() {
    int n, q;
    cin >> n >> q;

    // Read input
    for (int i = 0; i < n; ++i) cin >> a[i];

    vector<Query> queries(q);
    for (int i = 0; i < q; ++i) {
        cin >> queries[i].l >> queries[i].r;
        queries[i].l--; queries[i].r--; // 0-based
        queries[i].id = i;
    }

    sort(queries.begin(), queries.end());
    vector<int> ans(q);

    // Initialize Global State
    memset(first_occ, -1, sizeof first_occ);
    memset(last_occ, -1, sizeof last_occ);
    memset(first_brute, -1, sizeof first_brute);

    int num_blocks = (n + SQ - 1) / SQ;
    int q_idx = 0;

    for (int b = 0; b < num_blocks; ++b) {
        int block_bound = min(n, (b + 1) * SQ);

        int ans_R = 0; // State answer for the right pointer
        int R_ptr = block_bound;
        vector<int> history_R; // To clear completely at the end of the block

        while (q_idx < q && queries[q_idx].l / SQ == b) {
            auto [l, r, id] = queries[q_idx];

            // ==========================================
            // CASE A: SMALL QUERY (Inside same block) -> Brute Force
            // ==========================================
            if (r < block_bound) {
                int temp_ans = 0;
                vector<int> history_brute;

                for (int i = l; i <= r; ++i) {
                    int val = a[i];
                    if (first_brute[val] == -1) {
                        first_brute[val] = i;
                        history_brute.push_back(val);
                    }
                    temp_ans = max(temp_ans, i - first_brute[val]); // Problem logic
                }
                ans[id] = temp_ans;

                // Rollback brute force state
                for (int val : history_brute) first_brute[val] = -1;

                q_idx++;
                continue;
            }

            // ==========================================
            // CASE B: NORMAL QUERY
            // ==========================================

            // Step 1: Expand Right Pointer (Monotonic)
            while (R_ptr <= r) {
                int val = a[R_ptr];
                if (first_occ[val] == -1) {
                    first_occ[val] = R_ptr;
                    history_R.push_back(val);
                }
                last_occ[val] = R_ptr;
                ans_R = max(ans_R, R_ptr - first_occ[val]); // Problem logic
                R_ptr++;
            }

            // Step 2: Expand Left Pointer (Temporary)
            int temp_ans = ans_R;
            vector<int> history_L;

            for (int L_ptr = block_bound - 1; L_ptr >= l; --L_ptr) {
                int val = a[L_ptr];
                if (last_occ[val] == -1) {
                    last_occ[val] = L_ptr;
                    history_L.push_back(val);
                }
                temp_ans = max(temp_ans, last_occ[val] - L_ptr); // Problem logic
            }

            // Step 3: Record Answer
            ans[id] = temp_ans;

            // Step 4: Rollback Left Pointer ONLY
            for (int val : history_L) {
                last_occ[val] = -1; // Undo logic
            }

            q_idx++;
        }

        // ==========================================
        // END OF BLOCK: Clean up everything for the next block
        // ==========================================
        for (int val : history_R) {
            first_occ[val] = last_occ[val] = -1;
        }
    }

    for (int i = 0; i < q; ++i) cout << ans[i] << '\n';
}