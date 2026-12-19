// ============================================================================
// Gray Code & Inverse Gray Code
// ============================================================================
// When to use:
//   - Generate a cyclic permutation of all `2^N` N-bit masks where every two
//     adjacent masks (including last -> 0) differ in EXACTLY ONE bit.
//   - Toggle-cost subset iteration: maintain an incremental state across all
//     `2^N` subsets in O(1) per step instead of O(N) recomputation.
//   - 2D torus grid where every pair of adjacent cells differs by 1 bit:
//       cell(r, c) = (grayCode(r) << cols_bits) | grayCode(c).
//   - Towers of Hanoi: at step `k` (1-based), the bit that flips between
//     `grayCode(k - 1)` and `grayCode(k)` is `__builtin_ctzll(k)`.
//
// Complexities:
//   - grayCode:        O(1)
//   - inverseGrayCode: O(log G) (at most 63 iterations, or 6 XOR-shifts)
//   - Space:           O(1)
//
// Indexing & Traps:
//   - Non-negative masks only (`0 <= mask < 2^63`). Negative inputs are
//     rejected (returns -1) to avoid signed arithmetic right-shift corruption.
//   - Bijection on `[0, 2^N - 1]` for every `N >= 0` (including `N = 0` where
//     `grayCode(0) = 0`).
// ============================================================================

// Problem: Convert binary index `mask` to its reflected binary Gray code `G(mask)`.
// Idea: Bit `i` of `G(mask)` equals `bit(mask, i) ^ bit(mask, i + 1)`, which
//       is computed in one step as `mask ^ (mask >> 1)`.
// Traps: Guard `mask < 0` (returns -1) because arithmetic right shift of
//        negative integers sign-extends bit 63 and breaks the bijection.
// Complexity: Time O(1), Space O(1).
inline ll grayCode(ll mask) {
    if (mask < 0) return -1;
    return mask ^ (mask >> 1);
}

// Problem: Recover original index `mask` from its Gray code `g = grayCode(mask)`.
// Idea: Since `g = mask ^ (mask >> 1)`, XORing `g` with all right-shifted
//       copies `g >> 1, g >> 2, ...` telescopes to `mask`.
// Traps: Guard `g < 0` (returns -1) so `g >>= 1` always terminates at 0.
// Complexity: Time O(log G), Space O(1).
inline ll inverseGrayCode(ll g) {
    if (g < 0) return -1;
    ll n = 0;
    for (; g > 0; g >>= 1) n ^= g;
    return n;
}

int main() {
    int bits = 3; // 2^3 = 8 codes
    cout << "3-bit Gray code sequence:\n";
    for (int i = 0; i < (1 << bits); i++) {
        ll g = grayCode(i);
        ll inv = inverseGrayCode(g);
        cout << i << " -> " << g << " -> " << inv << "\n";
    }
    return 0;
}
