// ============================================================================
// Profile DP & Matrix Exponentiation (N x M Domino Tiling)
// ============================================================================
// When to use:
//   - Count ways to tile an N x M grid with 1x2 and 2x1 dominoes modulo MOD.
//   - Standard DP (`dominoTilingDP`): min(N, M) <= 10..12, max(N, M) <= 1e5.
//   - Matrix Exponentiation (`dominoTilingMat`): min(N, M) <= 6..7, M <= 1e18.
//   - Other variants:
//       * Grids with obstacles: use cell-by-cell Broken Profile DP O(N*M*2^N).
//       * Large irregular grid (existence only, N, M <= 50): chessboard
//         bipartite matching (Hopcroft-Karp), perfect tiling iff flow == cells/2.
//
// Complexities (n = min(N, M), m = max(N, M)):
//   - can(a, b, n):    O(1) bitwise validity check
//   - dominoTilingDP:  O(4^n + m * |valid_transitions|), Space O(2^n + |edges|)
//   - dominoTilingMat: O(8^n * log m), Space O(4^n)
//
// Indexing & Traps:
//   - Both solvers orient the grid so n <= m (swapping dimensions when needed).
//   - Empty grid (n == 0 or m == 0) has 1 valid tiling; negative dims return 0.
//   - Odd area (both n and m odd) immediately returns 0 in O(1).
//   - Guarded by MAXN_DP and MAXN_MAT; returns -1 if min(n, m) exceeds limit.
//   - Fully local state (no global DP/adj arrays): safe for multiple testcases.
// ============================================================================

const int MOD = 1e9 + 7; // UPDATE: problem modulus
const int MAXN_DP = 12;  // UPDATE: max min(n, m) for column DP (4^n transitions)
const int MAXN_MAT = 7;  // UPDATE: max min(n, m) for Matrix Exp (8^n per mult)

// Problem: Verify in O(1) whether protruding mask `a` (from left column) can
//          transition to protruding mask `b` (into next column) on height `n`.
// Idea: (1) `a & b == 0` ensures no cell is double-occupied by horizontal
//       dominoes. (2) Remaining empty cells `x = (~a & ~b) & ((1 << n) - 1)`
//       must be filled by vertical 2x1 dominoes (disjoint adjacent `11` pairs).
//       Each `11` pair has value 3 * 2^k, so `x` is valid iff `x % 3 == 0` and
//       `y = x / 3` has no adjacent 1-bits (`(y & (y << 1)) == 0`).
// Traps: Requires 0 <= n <= 29 and 0 <= a, b < (1 << n).
// Complexity: Time O(1), Space O(1).
bool can(int a, int b, int n) {
    if (a & b) return false;

    int x = ((~a & ~b) & ((1 << n) - 1));
    if (x % 3 != 0) return false;

    int y = x / 3;
    return (y & (y << 1)) == 0;
}

// Problem: Count ways to completely tile an n x m grid with 1x2 and 2x1
//          dominoes modulo MOD using column-by-column Profile DP.
// Idea: Swap n, m so n <= m. Precompute valid mask transitions `adj[mask]`.
//       `dp[mask]` = ways to tile processed columns with `mask` protruding
//       into the next column. Use a rolling 1D array to keep O(2^n) memory.
// Traps: Returns 0 on negative dimensions or odd area, 1 if n == 0 or m == 0,
//        and -1 if min(n, m) > MAXN_DP.
// Complexity: Time O(4^n + m * |transitions|), Space O(2^n + |transitions|).
int dominoTilingDP(int n, int m) {
    if (n < 0 || m < 0) return 0;
    if (n == 0 || m == 0) return 1;
    if ((n & 1) && (m & 1)) return 0;
    if (n > m) swap(n, m);
    if (n > MAXN_DP) return -1;

    int states = 1 << n;
    vector<vector<int>> adj(states);
    for (int i = 0; i < states; i++) {
        for (int j = 0; j < states; j++) {
            if (can(i, j, n)) adj[i].push_back(j);
        }
    }

    // Rolling 1D DP: dp[mask] = ways to reach column i with protruding `mask`
    vector<int> dp(states, 0), ndp(states, 0);
    dp[0] = 1;

    for (int col = 0; col < m; col++) {
        fill(ndp.begin(), ndp.end(), 0);
        for (int j = 0; j < states; j++) {
            if (dp[j] == 0) continue;
            for (int nxt : adj[j]) {
                ndp[nxt] += dp[j];
                if (ndp[nxt] >= MOD) ndp[nxt] -= MOD;
            }
        }
        dp.swap(ndp);
    }

    return dp[0];
}

// Problem: Square matrix multiplication and binary exponentiation modulo MOD.
// Idea: Standard i-k-j loop order with zero-skip optimization and 64-bit
//       intermediate products (`1LL * mat[i][k] * other.mat[k][j]`).
// Traps: Keep `sz <= 128` for O(sz^3 * log exp) time budget.
// Complexity: Multiply O(sz^3), Power O(sz^3 * log exp), Space O(sz^2).
struct Matrix {
    int sz;
    vector<vector<int>> mat;

    Matrix(int _sz = 0) : sz(_sz), mat(_sz, vector<int>(_sz, 0)) {}

    void make_identity() {
        for (int i = 0; i < sz; i++) {
            fill(mat[i].begin(), mat[i].end(), 0);
            mat[i][i] = 1;
        }
    }

    Matrix operator*(const Matrix &other) const {
        Matrix res(sz);
        for (int i = 0; i < sz; i++) {
            for (int k = 0; k < sz; k++) {
                if (mat[i][k] == 0) continue;
                for (int j = 0; j < sz; j++) {
                    res.mat[i][j] = (int)((res.mat[i][j] + 1LL * mat[i][k] * other.mat[k][j]) % MOD);
                }
            }
        }
        return res;
    }
};

Matrix power(Matrix base, ll exp) {
    Matrix res(base.sz);
    res.make_identity();
    while (exp > 0) {
        if (exp & 1) res = res * base;
        base = base * base;
        exp >>= 1;
    }
    return res;
}

// Problem: Count ways to tile an n x m grid with huge m <= 10^18 modulo MOD.
// Idea: Build the (2^n) x (2^n) transition matrix T where T[a][b] = can(a, b).
//       Starting at mask 0 and ending at mask 0 after m columns equals
//       (T^m)[0][0].
// Traps: Swaps n and m if m < n. Returns 0 on negative dims or odd area, 1 if
//        n == 0 or m == 0, and -1 if min(n, m) > MAXN_MAT.
// Complexity: Time O(8^n * log m), Space O(4^n).
int dominoTilingMat(int n, ll m) {
    if (n < 0 || m < 0) return 0;
    if (n == 0 || m == 0) return 1;
    if ((n & 1) && (m & 1)) return 0;
    if (m < n) {
        int tmp = n;
        n = (int)m;
        m = tmp;
    }
    if (n > MAXN_MAT) return -1;

    int states = 1 << n;
    Matrix T(states);
    for (int i = 0; i < states; i++) {
        for (int j = 0; j < states; j++) {
            if (can(i, j, n)) T.mat[i][j] = 1;
        }
    }

    Matrix T_M = power(T, m);
    return T_M.mat[0][0];
}

int main() {
    cout << "2 x 3 tiling (DP):  " << dominoTilingDP(2, 3) << "\n";
    cout << "4 x 7 tiling (DP):  " << dominoTilingDP(4, 7) << "\n";
    cout << "4 x 7 tiling (Mat): " << dominoTilingMat(4, 7) << "\n";
    cout << "2 x 10^12 (Mat):    " << dominoTilingMat(2, 1000000000000LL) << "\n";
    cout << "3 x 3 odd area:     " << dominoTilingDP(3, 3) << "\n";
    return 0;
}
