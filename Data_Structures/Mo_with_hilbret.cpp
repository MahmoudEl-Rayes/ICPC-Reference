// Mo's Algorithm (Hilbert Curve Sorting) with Asymmetric Updates
// Solves offline range queries on arrays in O(N sqrt(Q)) time.
//
// Why Hilbert Curve?
// Sorting queries along a space-filling Hilbert curve minimizes the Manhattan
// distance between consecutive query endpoints (L, R). This reduces the pointer
// movement constant factor by about 2x to 3x compared to standard N/sqrt(Q) block sorting.
//
// Why Asymmetric Updates?
// Standard Mo's uses just `add(idx)` and `del(idx)`. However, when dealing with
// Prefix Arrays (e.g., prefix sums, prefix XORs), adding an element to the left
// side of the window often requires a different mathematical inverse than adding
// it to the right side. The `_l` and `_r` variants safely handle this split logic.
//
// Usage:
// MoHilbert mo;
// mo.addQuery(l, r, i);           // 1. Add all queries (0-indexed or 1-indexed)
// vector<int> ans = mo.process(); // 2. Process offline and return answers in original order

// Computes the 1D Hilbert curve coordinate for a 2D point (x, y)
inline int64_t hilbertOrder(int x, int y, int pow, int rotate) {
    if (pow == 0) return 0;

    int hpow = 1 << (pow - 1);
    int seg = (x < hpow) ? ((y < hpow) ? 0 : 3) : ((y < hpow) ? 1 : 2);
    seg = (seg + rotate) & 3;

    const int rotateDelta[4] = {3, 0, 0, 1};
    int nx = x & (x ^ hpow), ny = y & (y ^ hpow);
    int nrot = (rotate + rotateDelta[seg]) & 3;

    int64_t subSquareSize = int64_t(1) << (2 * pow - 2);
    int64_t ans = seg * subSquareSize;
    int64_t add = hilbertOrder(nx, ny, pow - 1, nrot);

    ans += (seg == 1 || seg == 2) ? add : (subSquareSize - add - 1);
    return ans;
}

struct query {
    int l, r, idx;
    int64_t ord;

    // Calculates Hilbert order for coordinate space up to 2^21 (~2 million)
    // This safely covers array limits in nearly all CP problems.
    inline void calcOrder() {
        ord = hilbertOrder(l, r, 21, 0);
    }

    bool operator<(const query &b) const {
        return ord < b.ord;
    }
};