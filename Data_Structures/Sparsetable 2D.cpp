// 2D Sparse Table (Static 2D Range Query / RMQ)
// A static data structure that answers 2D subgrid queries over an immutable
// matrix. Uses strictly 0-BASED INDEXING and INCLUSIVE query rectangles [r1, r2] x [c1, c2].
//
// --- O(1) QUERIES ---
// 1. `Query(r1, c1, r2, c2)` - O(1) (Idempotent / Overlap-Friendly Operations):
//    - Valid ONLY when combining overlapping ranges does not change the answer
//      (X op X = X).
//    - Supported Operations: `min`, `max`, `gcd`, `bit_and (&)`, `bit_or (|)`.
//    - Why: It covers the target rectangle using four overlapping power-of-2 sub-rectangles.
//
// --- HOW TO CONFIGURE BASED ON THE PROBLEM ---
// 1. Change `neutral` (Identity Element):
//    - Min: `1e9` (or `2e18` if using long long)
//    - Max: `-1e9` (or `-2e18`)
//    - GCD / OR: `0`
//    - Bitwise AND: `~0` (-1 in two's complement, all bits set to 1)
// 2. Modify `merge(first, second)`:
//    - Replace `max(first, second)` with your desired operation (`min`, `gcd`).
//
// --- WHY USE THIS OVER A 2D SEGMENT TREE? ---
// - For static matrices with idempotent operations (`min`, `max`, `gcd`), O(1) query
//   time is significantly faster than a 2D Segment Tree's O(log N * log M).
// - Exceptionally short to write compared to 2D Segment Trees.
//
// Time Complexities:
// - Build: O(N * M * log N * log M)
// - Query: O(1) for idempotent operations
//
// Space Complexity: O(N * M * log N * log M)
//
// Usage:
// // See main() below for a complete simulation
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;

struct SparseTable2D {
    int N, M;
    // update this variable to a value that has no effect on the answer of the operation
    int neutral = -1e9; // set to -1e9 for Max queries, 1e9 for Min queries

    // st[logN][logM][N][M] - Ordered this way for better memory locality
    vector<vector<vector<vector<int>>>> st;

    SparseTable2D() : SparseTable2D(0, 0) {}
    SparseTable2D(int N, int M) {
        this->N = N;
        this->M = M;
    }
    SparseTable2D(int N, int M, const vector<vector<int>> &mat) : SparseTable2D(N, M) {
        Build(mat);
    }

    // update this function for the desired operation
    int merge(int first, int second) {
        return max(first, second);
    }

    void Build(const vector<vector<int>> &mat) {
        // O(N * M * log(N) * log(M))
        int lgN = __lg(N);
        int lgM = __lg(M);

        st.assign(lgN + 1, vector<vector<vector<int>>>(lgM + 1,
                vector<vector<int>>(N, vector<int>(M, neutral))));

        // Base case: 1x1 rectangles
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < M; j++) {
                st[0][0][i][j] = mat[i][j];
            }
        }

        // DP transitions
        for (int a = 0; a <= lgN; a++) {
            for (int b = 0; b <= lgM; b++) {
                if (a == 0 && b == 0) continue;

                for (int i = 0; i + (1 << a) <= N; i++) {
                    for (int j = 0; j + (1 << b) <= M; j++) {
                        if (a == 0) {
                            // Merge horizontally
                            st[a][b][i][j] = merge(st[a][b - 1][i][j],
                                                   st[a][b - 1][i][j + (1 << (b - 1))]);
                        } else {
                            // Merge vertically
                            st[a][b][i][j] = merge(st[a - 1][b][i][j],
                                                   st[a - 1][b][i + (1 << (a - 1))][j]);
                        }
                    }
                }
            }
        }
    }

    int Query(int r1, int c1, int r2, int c2) {
        // O(1)
        int lenR = r2 - r1 + 1;
        int lenC = c2 - c1 + 1;
        int a = __lg(lenR);
        int b = __lg(lenC);

        // Combine the 4 overlapping power-of-2 sub-rectangles that cover [r1, r2] x [c1, c2]
        int max1 = merge(st[a][b][r1][c1], st[a][b][r2 - (1 << a) + 1][c1]);
        int max2 = merge(st[a][b][r1][c2 - (1 << b) + 1], st[a][b][r2 - (1 << a) + 1][c2 - (1 << b) + 1]);

        return merge(max1, max2);
    }
};

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    // Example: 2D Range Maximum Query over a 3x4 matrix
    vector<vector<int>> mat = {
            {1, 2, 3, 4},
            {5, 6, 12, 8},
            {9, 10, 11, 2}
    };
    int n = mat.size();
    int m = mat[0].size();

    // 1. Build the 2D Sparse Table in O(N*M*log(N)*log(M))
    SparseTable2D st(n, m, mat);

    // 2. O(1) RMQ query for sub-grid from (0,1) to (2,2)
    // Values: {2, 3}, {6, 12}, {10, 11}
    cout << "Max in [(0,1) to (2,2)]: " << st.Query(0, 1, 2, 2) << "\n"; // Expected: 12

    // 3. O(1) RMQ query for a single row segment from (1,0) to (1,2)
    // Values: {5, 6, 12}
    cout << "Max in [(1,0) to (1,2)]: " << st.Query(1, 0, 1, 2) << "\n"; // Expected: 12

    // 4. O(1) RMQ query for the whole matrix
    cout << "Max in whole matrix: " << st.Query(0, 0, 2, 3) << "\n";     // Expected: 12

    return 0;
}