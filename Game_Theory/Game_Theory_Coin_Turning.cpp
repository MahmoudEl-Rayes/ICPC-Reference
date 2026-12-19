// ============================================================================
// Game Theory: 1D/2D/3D Coin Turning Family, Tartan Theorem & 64-bit Nim Mul
// ============================================================================
//
// ============================================================================
// 1. IDENTIFICATION CHECKLIST (SPOT ANY COIN-TURNING / BULB-TOGGLE GAME)
// ============================================================================
// A game belongs to the Coin-Turning family iff ALL 3 conditions hold:
//   1) Binary State: Every cell/coin/bulb is binary (0/1, Off/On, Tail/Head).
//   2) Strict Monotonic Anchor: Every legal move MUST flip the MAXIMUM
//      (rightmost in 1D; southeast / lexicographically largest in 2D/3D)
//      affected cell strictly from 1 -> 0 (Head -> Tail).
//   3) Left/Upper Toggles Only: Any other cells toggled in the same move must
//      have coordinates <= the anchor cell (they may flip 0 -> 1 OR 1 -> 0).
//
// WHY ALL ACTIVE '1's DECOMPOSE INTO INDEPENDENT SUBGAMES:
//   - Suppose a board has multiple Heads (1s). Pretend each Head is an
//     independent single-Head subgame, and allow multiple Heads to overlap on
//     the same cell (mod 2).
//   - Whenever a move toggles a cell that ALREADY has a Head, creating a
//     second overlapping Head on that cell, the two identical subgames have
//     identical SG value g, and `g ^ g = 0` - matching the physical rule that
//     toggling a cell twice cancels back to Tail (0)!
//   - Therefore, for EVERY Coin-Turning game (under Normal Play: last mover
//     wins, terminal = all 0s):
//         Total SG = XOR of g(pos) over all currently active '1's (Heads)!
//     First player wins iff Total SG != 0.
//
// GOLDEN CONTEST RULE:
//   - Whenever an unfamiliar Coin-Turning / Light-Toggle variant appears in
//     contest, write a 10-line brute-force `mex` DP for x = 0..20 and print
//     g(x). 90% of contest variants immediately reveal an O(1) closed form
//     (`lowbit`, `popcount`, `mod`, `x`, or `Nim_Mul`).
//
// ============================================================================
// 2. COMPLETE BREAKDOWN OF ALL 9 COIN-TURNING VARIATIONS
// ============================================================================
// (1) 1D Turning Turtles:
//     * Setup: Row of coins, 1-BASED indices 1, 2, ..., n.
//     * Legal Move: Pick a Head at x (1 <= x <= n), flip x from H -> T, and
//       OPTIONALLY flip 1 other coin at any y with 1 <= y < x.
//     * Terminal: All Tails (Normal Play loses).
//     * Formula (1-BASED!): g(x) = x.
//     * Intuition: Flipping x alone moves x -> 0; flipping {x, y} replaces x
//       with y (0 <= y < x), identical to a standard Nim pile of size x!
//     * Indexing Trap: MUST be 1-based (`g(1) = 1`, since x = 1 can flip alone).
//       With 0-based indices 0..n-1, `g(x) = x + 1`!
//
// (2) Misere Turning Turtles (Last player to flip a Head LOSES):
//     * Setup & Moves: Identical to 1D Turning Turtles (1-based indices 1..n).
//     * Terminal: All Tails (current player WINS).
//     * Formula: Identical to Misere Nim on the pile sizes {x : coin x is H}!
//         - If AT LEAST ONE active Head has x > 1: Normal rule (XOR != 0 wins).
//         - If ALL active Heads have x <= 1 (i.e. only coin 1 can be H):
//           winner FLIPS! (0 Heads -> First wins; coin 1 alone -> First loses.)
//     * Caution: Remember multiple coins cannot share index 1 in Turning Turtles
//       (mod 2 cancels them), so "all active Heads <= 1" means either empty
//       board (Win) or single Head at x = 1 (Lose).
//
// (3) 1D Twins:
//     * Setup: Row of coins, 0-BASED indices 0, 1, ..., n - 1.
//     * Legal Move: Pick a Head at x >= 1 and MUST flip EXACTLY ONE other coin
//       at y with 0 <= y < x (cannot flip a single coin alone!).
//     * Terminal: No Head at x >= 1 (a Head at x = 0 is stuck and inert!).
//     * Formula (0-BASED!): g(x) = x  (so g(0) = 0, g(1) = 1, g(2) = 2, ...).
//     * Indexing Trap: With 1-based indices 1..n, `g(x) = x - 1` (coin 1 cannot
//       move because no coin exists to its left!).
//
// (4) Bounded Turning Turtles / Bounded Twins (Distance Limit <= k):
//     * Variant A - 0-BASED Bounded Twins:
//       Pick Head x >= 1 and MUST flip one coin y with max(0, x - k) <= y < x.
//       Formula (0-BASED): g(x) = x % (k + 1).
//       (Coin 0 is stuck -> g(0) = 0; each x reaches {x-k, ..., x-1}.)
//     * Variant B - 1-BASED Bounded Turning Turtles:
//       Pick Head x >= 1; either flip {x, y} with max(1, x - k) <= y < x, OR
//       flip x ALONE ONLY IF x <= k (imagine virtual coin 0 at index 0, so
//       flipping x alone is flipping {x, 0} which has distance x - 0 <= k!).
//       Formula (1-BASED): g(x) = x % (k + 1).
//     * CRITICAL TRAP: If flipping x ALONE is allowed for ALL x regardless of k,
//       then 0 is reachable from EVERY x, so g(x) is NEVER 0 for x >= 1, and
//       `x % (k + 1)` is WRONG! Always verify whether single-flip is gated by
//       `x <= k`!
//
// (5) Mock Turtles:
//     * Setup: Row of coins, 0-BASED indices 0, 1, ..., n - 1.
//     * Legal Move: Pick Head x (x >= 0), flip x from H -> T, and OPTIONALLY
//       flip 1 OR 2 other coins strictly left of x (total 1, 2, or 3 coins).
//     * Terminal: All Tails (Normal Play loses).
//     * Formula (0-BASED!): g(x) = x-th Odious Number (non-negative integers
//       with ODD popcount: 1, 2, 4, 7, 8, 11, 13, 14, 16, 19, 21, 22, ...):
//           g(x) = 2 * x + (1 - (__builtin_popcountll(x) & 1))
//       (Equivalently: 2*x if popcount(2*x) is odd, else 2*x + 1.)
//     * Thue-Morse Connection: The Odious Numbers are the exact 1-positions of
//       the Thue-Morse sequence (T[n] = popcount(n) & 1), which also appears in
//       Strings, Constructive Algorithms, and Digit DP!
//     * INSTANT SHORTCUT (No Odious computation needed for win/lose!):
//       Because `odious ^ odious = evil` (even popcount) and `evil ^ odious =
//       odious` (odd popcount, hence NEVER 0!):
//         - ODD number of Heads: First ALWAYS WINS (XOR is odious > 0)!
//         - EVEN number of Heads: Bit 0 of every g(x) cancels out in XOR, so
//           `XOR g(x) == 0` iff `XOR x == 0` -> reduces directly to Normal Nim
//           on the 0-based positions `x`!
//
// (6) Ruler Game:
//     * Setup: Row of coins, 1-BASED indices 1, 2, ..., n.
//     * Legal Move: Pick Head x (1 <= x <= n) and any y with 1 <= y <= x, and
//       toggle EVERY coin in the contiguous segment [y, x] (if y == x, flips
//       only coin x).
//     * Terminal: All Tails (Normal Play loses).
//     * Formula (1-BASED!): g(x) = lowbit(x) = x & -x
//       (largest power of 2 dividing x: 1, 2, 1, 4, 1, 2, 1, 8, 1, 2, 1, 4, ...).
//     * Fenwick Tree / BIT Connection: Prefix XORs of g(1..x) hit every value
//       < lowbit(x) because lowbit(x) is the exact block length of a Fenwick
//       Tree! (Note: flipping [y, x] changes total SG by `g(y)^...^g(x)`.)
//
// (7) Grunt Turtles:
//     * Setup: Row of coins, 0-BASED indices 0, 1, ..., n - 1.
//     * Legal Move: Pick Head x >= 3 and any integer i with 1 <= i < x / 2
//       (strictly unequal split), and toggle the 4 coins {0, i, x - i, x}.
//     * Terminal: No Head at x >= 3 (coins 0, 1, 2 cannot move -> g(0)=g(1)=g(2)=0).
//     * Formula (0-BASED!):
//           g(x) = mex({ g(i) ^ g(x - i) : 1 <= i < x / 2 })
//       Notice coin 0 has g(0) = 0, so toggling 0 contributes `^ 0`! Thus Grunt
//       Turtles produces the EXACT SAME SG sequence as Grundy's Game (splitting
//       a pile into two unequal non-empty piles; whether Grundy's Game is
//       eventually periodic is a famous open problem - compute via DP!).
//
// (8) 2D Acrostic Twins:
//     * Setup: 2D grid of coins, 0-BASED coordinates (x, y) with x, y >= 0.
//     * Legal Move: Pick Head (x, y) and flip ONE other coin EITHER strictly
//       above in the same column `(x', y)` (`0 <= x' < x`), OR strictly left in
//       the same row `(x, y')` (`0 <= y' < y`). Cannot flip a single coin alone!
//     * Terminal: No Head outside (0, 0) (cell (0, 0) has no move -> g(0,0) = 0).
//     * Formula (0-BASED!): g(x, y) = x ^ y (ordinary Nim addition / XOR!).
//     * Intuition: Moving a coin left or up is identical to taking stones from
//       one of two Nim piles of sizes x and y, so SG = mex{x'^y, x^y'} = x ^ y!
//     * Indexing Trap: With 1-based grid (1..R, 1..C), `g(x, y) = (x - 1) ^ (y - 1)`.
//
// (9) 2D Turning Corners & 3D Cuboids:
//     * 2D Turning Corners (0-BASED non-degenerate):
//       Pick Head (x2, y2) with x2 >= 1, y2 >= 1, and pick any 0 <= x1 < x2,
//       0 <= y1 < y2; toggle all 4 corners:
//           (x2, y2), (x1, y2), (x2, y1), (x1, y1).
//       Row 0 and Col 0 cannot be the southeast corner -> g(0, y) = g(x, 0) = 0.
//       Formula (0-BASED): g(x, y) = Nim_Mul(x, y).
//       WHY: By Nimber distributivity,
//           (x1 ^ x2) (*) (y1 ^ y2) = (x1*y1) ^ (x1*y2) ^ (x2*y1) ^ (x2*y2),
//       so `x2 (*) y2 = mex{ (x1*y1) ^ (x1*y2) ^ (x2*y1) : x1 < x2, y1 < y2 }`!
//     * 2D Degenerate Variant (1-BASED!): If you MAY also flip just 1 coin
//       `(x, y)` or a 1D pair `{(x, y), (x', y)}` or `{(x, y), (x, y')}`, add
//       virtual row 0 and col 0 (which are always 0 and ignored): simply use
//       1-BASED coordinates `(x, y)` (`x, y >= 1`) with `Nim_Mul(x, y)`!
//     * 3D Turning Cuboids:
//       Pick Head (x2, y2, z2) and any x1 < x2, y1 < y2, z1 < z2; toggle all 8
//       corners of the cuboid `[x1..x2] x [y1..y2] x [z1..z2]`.
//       Formula: g(x, y, z) = Nim_Mul3(x, y, z) = Nim_Mul(Nim_Mul(x, y), z).
//       (0-based if strictly 8-corner moves; 1-based if flat/point moves allowed.)
//
// ============================================================================
// 3. TARTAN THEOREM (G = G1 x G2) & WINNING MOVE RECONSTRUCTION
// ============================================================================
// - Theorem: Let G1 and G2 be two 1D Coin-Turning games with SG functions g1(x)
//   and g2(y). Define the 2D Tartan game `G1 x G2` where every legal move picks
//   a Head at `(x, y)` (the southeast corner), chooses a legal 1D move M1 in G1
//   with rightmost coin x and a legal 1D move M2 in G2 with rightmost coin y,
//   and toggles EVERY cell in the Cartesian product `M1 x M2`. Then:
//       g(x, y) = Nim_Mul(g1(x), g2(y)).
// - Classic Tartan Examples:
//     * Turning Corners = Twins x Twins         -> Nim_Mul(x, y)         [0-based x 0-based]
//     * Turning Turtles 2D = Turtles x Turtles  -> Nim_Mul(x, y)         [1-based x 1-based]
//     * Rugs (toggle ANY full rectangle [x1..x2] x [y1..y2] with Head at SE
//       corner (x2, y2)):
//       Rugs = Ruler x Ruler                    -> Nim_Mul(x&-x, y&-y)   [1-based x 1-based]
//     * Mock Turtles x Ruler                    -> Nim_Mul(odious(x), y&-y) [0-based x 1-based]
// - INDEXING TRAP: Track each dimension's 0-based vs 1-based convention
//   SEPARATELY when composing mixed Tartan games!
// - Finding a Winning Move in a Tartan Game (`tartan_find_corner`):
//     * Suppose total XOR is `X != 0`. Find an active Head at `(x, y)` with
//       `v = g(x, y) = v1 (*) v2` (`v1 = g1(x), v2 = g2(y)`) such that
//       `u = v ^ X < v`.
//     * We need `(u1, u2)` with `0 <= u1 < v1`, `0 <= u2 < v2` such that moving
//       x to SG `u1` in G1 and y to SG `u2` in G2 changes `v` to `u`:
//           (v1 ^ u1) (*) (v2 ^ u2) == u ^ (v1 (*) v2) = X.
//     * Since GF(2^64) is a field, for any candidate `u1 < v1`, `a = u1 ^ v1 != 0`
//       has unique inverse `a^{-1}`, giving `u2 = (X (*) a^{-1}) ^ v2`; check
//       `u2 < v2`. Then pick 1D moves M1 (`x -> u1`) and M2 (`y -> u2`) and
//       toggle every cell in `M1 x M2`!
//
// ============================================================================
// 4. 64-BIT NIM MULTIPLICATION (GF(2^(2^6)) = [0, 2^64 - 1])
// ============================================================================
// - Fermat 2-powers: F_i = 2^(2^i) for i = 0..5 -> 2, 4, 16, 256, 65536, 2^32.
// - Closedness: `[0, 2^64 - 1]` is a complete algebraic field under `(^, Nim_Mul)`
//   so `uint64_t` NEVER overflows for ANY 64-bit inputs (including >= 65536,
//   >= 2^32, and up to `UINT64_MAX`)!
// - Cache `nim_pre[256][256]` is purely mathematical and NEVER needs resets.
// ============================================================================

int nim_pre[256][256];

// Problem: Compute Nim product `x (*) y` where `x` is a power of 2 (or 0) for
//          any 64-bit `uint64_t` values.
// Idea: Let `M = 2^k` (`k in {1,2,4,8,16,32}`) be the largest Fermat 2-power
//       <= `max(x, y)`. Split `y = (s << k) ^ t`.
//       - If `x < M`: `(x (*) s) << k ^ (x (*) t)`.
//       - If `x >= M`: let `p = x >> k`, `d1 = p (*) s`, `d2 = p (*) t`;
//         using `M (*) M = M ^ (M / 2)`:
//         `((d1 ^ d2) << k) ^ ((M / 2) (*) d1)`.
// Traps: `x` MUST be 0 or a power of 2. Uses `uint64_t` bit shifts so full
//        64-bit values never overflow.
// Complexity: Time O(log^2(64)) (~10 ops), Space O(1).
uint64_t Nim_Mul_Power(uint64_t x, uint64_t y) {
    if (!x || !y) return 0;
    if (x == 1) return y;
    int k = 1;
    uint64_t mx = max(x, y);
    for (int s : {2, 4, 8, 16, 32})
        if (mx >= (1ULL << s)) k = s;
    uint64_t mask = (1ULL << k) - 1;
    uint64_t s = y >> k, t = y & mask;
    if (x <= mask)
        return (Nim_Mul_Power(x, s) << k) ^ Nim_Mul_Power(x, t);
    uint64_t p = x >> k;
    uint64_t d1 = Nim_Mul_Power(p, s);
    uint64_t d2 = Nim_Mul_Power(p, t);
    return ((d1 ^ d2) << k) ^ Nim_Mul_Power(1ULL << (k - 1), d1);
}

// Problem: Compute general 64-bit Nim product `x (*) y` in GF(2^64).
// Idea: Split `x = (p << k) ^ q`, `y = (s << k) ^ t` at the largest Fermat
//       2-power `M = 1ULL << k <= max(x, y)`. Using Karatsuba over GF(2):
//       `c1 = p*s`, `c3 = q*t`, `c1 ^ c2 = (p^q)*(s^t) ^ c3`, and
//       `x (*) y = ((c1 ^ c2) << k) ^ c3 ^ ((M / 2) (*) c1)`.
//       Cache `x, y < 256` in `nim_pre[256][256]`.
// Traps: `nim_pre` never needs testcase resets. Overflow-free on all `uint64_t`.
// Complexity: Time O(1) (<= 27 table lookups for 64-bit), Space O(256^2).
uint64_t Nim_Mul(uint64_t x, uint64_t y) {
    if (!x || !y) return 0;
    if (x == 1) return y;
    if (y == 1) return x;
    if (x < y) swap(x, y);
    if (x < 256 && nim_pre[x][y]) return (uint64_t)nim_pre[x][y];

    int k = 1;
    for (int s : {2, 4, 8, 16, 32})
        if (x >= (1ULL << s)) k = s;
    uint64_t mask = (1ULL << k) - 1;
    uint64_t p = x >> k, q = x & mask;
    uint64_t s = y >> k, t = y & mask;

    uint64_t c1 = Nim_Mul(p, s);
    uint64_t c3 = Nim_Mul(q, t);
    uint64_t c12 = Nim_Mul(p ^ q, s ^ t) ^ c3;
    uint64_t res = (c12 << k) ^ c3 ^ Nim_Mul_Power(1ULL << (k - 1), c1);
    if (x < 256) nim_pre[x][y] = (int)res;
    return res;
}

// Problem: Compute 3-way 64-bit Nim product `x (*) y (*) z` for 3D Cuboids.
// Idea: Nim multiplication is associative and commutative on GF(2^64).
// Traps: 0-based for strictly 8-corner cuboids; 1-based if flat/point allowed.
// Complexity: Time O(1), Space O(1).
uint64_t Nim_Mul3(uint64_t x, uint64_t y, uint64_t z) {
    return Nim_Mul(Nim_Mul(x, y), z);
}

// Problem: Compute multiplicative inverse `a^{-1}` in the Nimber field GF(2^64).
// Idea: In the smallest enclosing Fermat subfield GF(2^b) (b in {8,16,32,64}),
//       `a^(2^b - 2) = a^{-1}` by Lagrange's theorem.
// Traps: Requires `a != 0` (returns 0 if `a == 0`).
// Complexity: Time O(log(bit_width)) (~8..64 Nim_Mul calls), Space O(1).
uint64_t Nim_Inv(uint64_t a) {
    if (!a) return 0;
    uint64_t e = (a < 256 ? 254ULL
                : a < 65536 ? 65534ULL
                : a < (1ULL << 32) ? ((1ULL << 32) - 2)
                : ~1ULL);
    uint64_t res = 1;
    while (e) {
        if (e & 1) res = Nim_Mul(res, a);
        a = Nim_Mul(a, a);
        e >>= 1;
    }
    return res;
}

// Problem: Compute 0-based SG value of Mock Turtles (x-th Odious Number).
// Idea: `2*x` if popcount(x) is odd, else `2*x + 1`.
// Traps: 0-BASED! `g(0) = 1, g(1) = 2, g(2) = 4, g(3) = 7, ...`.
// Complexity: Time O(1), Space O(1).
uint64_t sg_mock_turtles(uint64_t x) {
    return 2 * x + (1 - (__builtin_popcountll(x) & 1));
}

// Problem: Compute 1-based SG value of the Ruler Game (`lowbit(x)`).
// Idea: Largest power of 2 dividing `x`.
// Traps: 1-BASED! `g(1) = 1, g(2) = 2, g(3) = 1, g(4) = 4, ...`.
// Complexity: Time O(1), Space O(1).
uint64_t sg_ruler(uint64_t x) {
    return x & (~x + 1);
}

// Problem: Compute 0-based SG value of Bounded Twins (distance limit <= k).
// Idea: Each position x reaches [max(0, x - k), x - 1], so `g(x) = x % (k + 1)`.
// Traps: 0-BASED for Bounded Twins (or 1-BASED for Bounded Turtles where single
//        flip is allowed ONLY for `x <= k`).
// Complexity: Time O(1), Space O(1).
uint64_t sg_bounded_twins(uint64_t x, uint64_t k) {
    return x % (k + 1);
}

// Problem: Compute 0-based SG value of 2D Acrostic Twins.
// Idea: Flipping one coin left in row or up in col equals 2-pile Nim -> `x ^ y`.
// Traps: 0-BASED! For 1-based grids use `(x - 1) ^ (y - 1)`.
// Complexity: Time O(1), Space O(1).
uint64_t sg_acrostic_twins(uint64_t x, uint64_t y) {
    return x ^ y;
}

// Problem: Compute 1-based SG value of 2D Rugs (Ruler x Ruler Tartan game).
// Idea: By Tartan Theorem, `g(x, y) = Nim_Mul(lowbit(x), lowbit(y))`.
// Traps: 1-BASED in both dimensions!
// Complexity: Time O(1), Space O(1).
uint64_t sg_rugs(uint64_t x, uint64_t y) {
    return Nim_Mul(sg_ruler(x), sg_ruler(y));
}

// Problem: Given Tartan component SG pair `(v1, v2)` and desired target SG
//          `target_u < Nim_Mul(v1, v2)`, find `(u1, u2)` with `u1 < v1, u2 < v2`
//          satisfying `(u1 ^ v1) (*) (u2 ^ v2) == target_u ^ (v1 (*) v2)`.
// Idea: Iterate over the smaller of `v1, v2` and solve directly in GF(2^64)
//       via `Nim_Inv`.
// Traps: Requires `target_u < Nim_Mul(v1, v2)` (otherwise no solution exists).
// Complexity: Time O(min(v1, v2) * log(bit_width)), Space O(1).
pair<uint64_t, uint64_t> tartan_find_corner(uint64_t v1, uint64_t v2, uint64_t target_u) {
    uint64_t w = target_u ^ Nim_Mul(v1, v2);
    if (v1 <= v2) {
        for (uint64_t u1 = 0; u1 < v1; u1++) {
            uint64_t u2 = Nim_Mul(w, Nim_Inv(u1 ^ v1)) ^ v2;
            if (u2 < v2) return {u1, u2};
        }
    } else {
        for (uint64_t u2 = 0; u2 < v2; u2++) {
            uint64_t u1 = Nim_Mul(w, Nim_Inv(u2 ^ v2)) ^ v1;
            if (u1 < v1) return {u1, u2};
        }
    }
    return {v1, v2};
}
