// ============================================================================
// 2D Polynomial Rolling Hash - Standalone
// ============================================================================
// When to use:
//   - O(1) subgrid equality queries, 2D pattern matching (find R x C pattern
//     inside N x M grid), or binary-searching largest identical square subgrid.
//
// Complexities (N x M grid):
//   - Build:  O(N * M)
//   - Query:  O(1)
// Space:      O(N * M) [4 bytes/cell via int]
//
// Indexing & Conventions:
//   - Input `grid` is standard 0-based: vector<string> or vector<vector<int>>.
//   - Query `get_hash(r1, c1, r2, c2)` is 1-BASED INCLUSIVE:
//     1 <= r1 <= r2 <= n, 1 <= c1 <= c2 <= m.
//
// Exact Recipes (What to do onsite):
//   1. 2D Pattern Matching (find R x C pattern P inside N x M grid G):
//      -> Build `Hash2D hg(G), hp(P);` (use 2 instances with different MOD/bases
//         if strict/hackable). Target = `hp.get_full_hash()`.
//      -> Loop r = 1 .. N - R + 1, c = 1 .. M - C + 1:
//         match if `hg.get_hash(r, c, r + R - 1, c + C - 1) == target`.
//   2. Double Hashing (Anti-Collision / Birthday Paradox on O(N^2 * M^2) subgrids):
//      -> Instantiate two Hash2D objects with different (MOD, B1, B2):
//           Hash2D h1(grid, 1000000007, 313, 317);
//           Hash2D h2(grid, 1000000009, 331, 337);
//         Compare pair {h1.get_hash(...), h2.get_hash(...)} or pack into ll:
//           (1LL * h1.get_hash(...) << 32) | h2.get_hash(...)
//
// Usage:
//   vector<string> grid = {"abc", "def", "ghi"};
//   Hash2D h(grid);
//   int sub = h.get_hash(1, 1, 2, 2); // 1-based inclusive 2x2 top-left square
//   int all = h.get_full_hash();      // entire grid
//
// Critical Traps:
//   - Single hash collision risk: 2D grids have O(N^2 * M^2) subgrids; use
//     Double Hashing (2 instances) whenever comparing many subgrids or on CF.
//   - Different-sized all-zero subgrids (in integer grids with 0s) all hash
//     to 0: always compare (r_len, c_len) too, or shift cell values by +1.
//   - 1-based queries only: passing r1 = 0 or c1 = 0 causes out-of-bounds RE.
//   - Ensure B1 and B2 are distinct primes > max cell value (for ASCII > 256).
// ============================================================================

struct Hash2D {
    int n = 0, m = 0;
    int MOD, B1, B2;
    vector<vector<int>> H;
    vector<int> pw1, pw2;

    Hash2D() : MOD(1000000007), B1(313), B2(317) {}

    // UPDATE: pass different (MOD, B1, B2) for a 2nd hash instance (Double Hash)
    Hash2D(const vector<string> &grid, int MOD = 1000000007, int B1 = 313, int B2 = 317)
        : MOD(MOD), B1(B1), B2(B2) {
        n = (int)grid.size();
        m = (int)grid[0].size();
        H.assign(n + 1, vector<int>(m + 1, 0));
        for (int i = 1; i <= n; i++) {
            for (int j = 1; j <= m; j++) {
                H[i][j] = grid[i - 1][j - 1];
            }
        }
        build();
    }

    Hash2D(const vector<vector<int>> &grid, int MOD = 1000000007, int B1 = 313, int B2 = 317)
        : MOD(MOD), B1(B1), B2(B2) {
        n = (int)grid.size();
        m = (int)grid[0].size();
        H.assign(n + 1, vector<int>(m + 1, 0));
        for (int i = 1; i <= n; i++) {
            for (int j = 1; j <= m; j++) {
                ll val = grid[i - 1][j - 1] % MOD; // UPDATE: add +1 if 0-cells must differ by size
                if (val < 0) val += MOD;
                H[i][j] = (int)val;
            }
        }
        build();
    }

    void build() {
        pw1.assign(n + 1, 1);
        pw2.assign(m + 1, 1);
        for (int i = 1; i <= n; i++) pw1[i] = (int)((1LL * pw1[i - 1] * B1) % MOD);
        for (int i = 1; i <= m; i++) pw2[i] = (int)((1LL * pw2[i - 1] * B2) % MOD);

        for (int i = 1; i <= n; i++) {
            for (int j = 1; j <= m; j++) {
                int val = H[i][j];
                ll term1 = (1LL * H[i - 1][j] * B1) % MOD;
                ll term2 = (1LL * H[i][j - 1] * B2) % MOD;
                ll term3 = (1LL * H[i - 1][j - 1] * B1) % MOD * B2 % MOD;

                ll cur = (term1 + term2 - term3 + val) % MOD;
                if (cur < 0) cur += MOD;
                H[i][j] = (int)cur;
            }
        }
    }

    // 1-based inclusive subgrid hash from (r1, c1) to (r2, c2)
    int get_hash(int r1, int c1, int r2, int c2) const {
        int r_len = r2 - r1 + 1;
        int c_len = c2 - c1 + 1;

        ll ans = H[r2][c2];
        ll sub1 = (1LL * H[r1 - 1][c2] * pw1[r_len]) % MOD;
        ll sub2 = (1LL * H[r2][c1 - 1] * pw2[c_len]) % MOD;
        ll add  = (1LL * H[r1 - 1][c1 - 1] * pw1[r_len]) % MOD * pw2[c_len] % MOD;

        ans = (ans - sub1 - sub2 + add) % MOD;
        if (ans < 0) ans += MOD;

        return (int)ans;
    }

    int get_full_hash() const {
        return get_hash(1, 1, n, m);
    }
};

int main() {
    vector<string> grid = {"aba", "bab", "aba"};
    Hash2D h(grid);
    cout << "Top-left == bottom-right 2x2: "
         << (h.get_hash(1, 1, 2, 2) == h.get_hash(2, 2, 3, 3)) << "\n";
    return 0;
}