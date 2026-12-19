// ============================================================================
// Bitset Tricks & Dynamic 64-Bit Word Bitset (with _Find_prev / _Find_last)
// ============================================================================
// When to use:
//   - Speed up boolean DP, reachability, subset-sum, or set-intersection loops
//     by a 64x constant factor: O(N / 64) per bulk operation.
//   - Use `std::bitset<MAXB>` when N is fixed at compile time and you only
//     need `_Find_first()` / `_Find_next(i)`.
//   - Use `Bitset` below when you need runtime size `n` (no `<tr2/dynamic_bitset>`
//     portability issues) OR reverse search `_Find_prev(i)` / `_Find_last()`.
//   - If N <= 128, consider `unsigned __int128` directly for zero overhead.
//
// Standard std::bitset<N> Cheat Sheet (GCC / libstdc++):
//   - b.set(pos), b.reset(pos), b.flip(pos), b[pos]       // O(1)
//   - b.set(), b.reset(), b.flip(), b.count(), b.any()    // O(N / 64)
//   - b._Find_first()                                     // lowest 1-bit or N
//   - b._Find_next(i)                                     // lowest 1-bit > i or N
//   - Iterate all 1s:
//       for (int i = b._Find_first(); i < (int)b.size(); i = b._Find_next(i))
//   - GCC hardware builtins (64-bit `ull`, UB on x == 0 for clz/ctz!):
//       __builtin_clzll(x), __builtin_ctzll(x), __builtin_popcountll(x)
//
// Complexities (N = number of bits):
//   - set / reset / flip / test:                              O(1)
//   - set_all / reset_all / flip_all / count / any / none:    O(N / 64)
//   - &= / |= / ^= / <<= / >>=:                               O(N / 64)
//   - _Find_first / _Find_next / _Find_prev / _Find_last:     O(N / 64)
//   - Space:                                                  O(N / 64)
//
// Indexing & Traps:
//   - 0-based bit indexing `[0 .. n - 1]`.
//   - Unused high bits above `n - 1` are ALWAYS masked to 0 (`mask_tail()`),
//     preventing garbage hits in `count()`, `any()`, `_Find_first()`, and `>>=`.
//   - Avoids `union` type-punning on `std::bitset` (which is strict-aliasing
//     UB and breaks on 32-bit-word Windows MinGW `unsigned long` layouts).
//   - Call `init(n)` between test cases to resize and zero all words.
// ============================================================================

using ull = unsigned long long;

const int MAXB = 200005; // UPDATE: maximum allowed bitset length

// Problem: Portable dynamic-size bitset supporting O(N/64) bitwise shifts,
//          set operations, forward scans (`_Find_first`, `_Find_next`), and
//          reverse scans (`_Find_prev`, `_Find_last`).
// Idea: Pack bits into 64-bit `ull` words (`w[pos >> 6]`, bit `pos & 63`) and
//       scan words with `__builtin_ctzll` / `__builtin_clzll` only after
//       checking `word != 0`. Maintain the invariant that bits `>= n` are 0.
// Traps: `init(bits)` clamps invalid `bits < 0 || bits > MAXB` to empty (`n=0`).
//        `_Find_first` / `_Find_next` return `n` if not found; `_Find_prev` /
//        `_Find_last` return `-1` if not found. All shifts avoid `<< 64` UB.
// Complexity: Time O(1) per bit op, O(N / 64) per bulk op; Space O(N / 64).
struct Bitset {
    int n = 0;
    int sz = 0;
    vector<ull> w;

    Bitset() {}
    Bitset(int bits) { init(bits); }

    void init(int bits) {
        if (bits < 0 || bits > MAXB) bits = 0;
        n = bits;
        sz = (n + 63) >> 6;
        w.assign(sz, 0ULL);
    }

    inline void mask_tail() {
        int rem = n & 63;
        if (sz > 0 && rem > 0) {
            w[sz - 1] &= (1ULL << rem) - 1ULL;
        }
    }

    inline int size() const { return n; }

    inline bool test(int pos) const {
        return ((w[pos >> 6] >> (pos & 63)) & 1ULL) != 0;
    }

    inline void set(int pos) {
        w[pos >> 6] |= (1ULL << (pos & 63));
    }

    inline void reset(int pos) {
        w[pos >> 6] &= ~(1ULL << (pos & 63));
    }

    inline void flip(int pos) {
        w[pos >> 6] ^= (1ULL << (pos & 63));
    }

    inline void set_all() {
        for (int i = 0; i < sz; i++) w[i] = ~0ULL;
        mask_tail();
    }

    inline void reset_all() {
        for (int i = 0; i < sz; i++) w[i] = 0ULL;
    }

    inline void flip_all() {
        for (int i = 0; i < sz; i++) w[i] = ~w[i];
        mask_tail();
    }

    inline int count() const {
        int res = 0;
        for (int i = 0; i < sz; i++) res += __builtin_popcountll(w[i]);
        return res;
    }

    inline bool any() const {
        for (int i = 0; i < sz; i++) {
            if (w[i] != 0ULL) return true;
        }
        return false;
    }

    inline bool none() const { return !any(); }

    // Lowest set bit index in [0..n-1], or `n` if none.
    int _Find_first() const {
        for (int b = 0; b < sz; b++) {
            if (w[b] != 0ULL) return (b << 6) + __builtin_ctzll(w[b]);
        }
        return n;
    }

    // Lowest set bit index strictly greater than `i`, or `n` if none.
    int _Find_next(int i) const {
        if (i < 0) return _Find_first();
        i++;
        if (i >= n) return n;
        int b = i >> 6;
        int bit = i & 63;
        ull cur = w[b] & (~0ULL << bit);
        if (cur != 0ULL) return (b << 6) + __builtin_ctzll(cur);
        for (b++; b < sz; b++) {
            if (w[b] != 0ULL) return (b << 6) + __builtin_ctzll(w[b]);
        }
        return n;
    }

    // Highest set bit index strictly less than `i`, or `-1` if none.
    int _Find_prev(int i) const {
        if (i <= 0 || n == 0) return -1;
        if (i > n) i = n;
        int pos = i - 1;
        int b = pos >> 6;
        int bit = pos & 63;
        ull mask = (bit == 63) ? ~0ULL : ((1ULL << (bit + 1)) - 1ULL);
        ull cur = w[b] & mask;
        if (cur != 0ULL) return (b << 6) + 63 - __builtin_clzll(cur);
        for (b--; b >= 0; b--) {
            if (w[b] != 0ULL) return (b << 6) + 63 - __builtin_clzll(w[b]);
        }
        return -1;
    }

    // Highest set bit index in [0..n-1], or `-1` if none.
    inline int _Find_last() const {
        return _Find_prev(n);
    }

    Bitset &operator&=(const Bitset &o) {
        int lim = min(sz, o.sz);
        for (int i = 0; i < lim; i++) w[i] &= o.w[i];
        for (int i = lim; i < sz; i++) w[i] = 0ULL;
        mask_tail();
        return *this;
    }

    Bitset &operator|=(const Bitset &o) {
        int lim = min(sz, o.sz);
        for (int i = 0; i < lim; i++) w[i] |= o.w[i];
        mask_tail();
        return *this;
    }

    Bitset &operator^=(const Bitset &o) {
        int lim = min(sz, o.sz);
        for (int i = 0; i < lim; i++) w[i] ^= o.w[i];
        mask_tail();
        return *this;
    }

    Bitset &operator<<=(int k) {
        if (k <= 0 || sz == 0) return *this;
        if (k >= n) {
            reset_all();
            return *this;
        }
        int ws = k >> 6;
        int bs = k & 63;
        if (bs == 0) {
            for (int i = sz - 1; i >= ws; i--) w[i] = w[i - ws];
        } else {
            for (int i = sz - 1; i > ws; i--) {
                w[i] = (w[i - ws] << bs) | (w[i - ws - 1] >> (64 - bs));
            }
            w[ws] = w[0] << bs;
        }
        for (int i = 0; i < ws; i++) w[i] = 0ULL;
        mask_tail();
        return *this;
    }

    Bitset &operator>>=(int k) {
        if (k <= 0 || sz == 0) return *this;
        if (k >= n) {
            reset_all();
            return *this;
        }
        int ws = k >> 6;
        int bs = k & 63;
        int lim = sz - 1 - ws;
        if (bs == 0) {
            for (int i = 0; i <= lim; i++) w[i] = w[i + ws];
        } else {
            for (int i = 0; i < lim; i++) {
                w[i] = (w[i + ws] >> bs) | (w[i + ws + 1] << (64 - bs));
            }
            w[lim] = w[sz - 1] >> bs;
        }
        for (int i = lim + 1; i < sz; i++) w[i] = 0ULL;
        return *this;
    }
};

int main() {
    Bitset b(200);
    b.set(5);
    b.set(64);
    b.set(130);
    b.set(199);

    cout << "First: " << b._Find_first() << ", Next(64): " << b._Find_next(64) << "\n";
    cout << "Last:  " << b._Find_last() << ", Prev(130): " << b._Find_prev(130) << "\n";

    cout << "All set bits descending:";
    for (int i = b._Find_last(); i != -1; i = b._Find_prev(i)) {
        cout << " " << i;
    }
    cout << "\n";
    return 0;
}
