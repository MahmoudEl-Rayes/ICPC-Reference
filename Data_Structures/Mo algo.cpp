// Mo's Algorithm (Offline Query Processing)
// Solves range queries in O((N + Q) * sqrt(N)) by sorting them in Hilbert/Block order.
// Current setup is 1-BASED INDEXING.
// To change to 0-BASED: Change `curL = 1, curR = 0` to `curL = 0, curR = -1` in process().
//
// Usage:
// int block_size = max(1, n / (int)sqrt(q)); // Optimal block size
// Mo mo(n, block_size);
// mo.addQuery(l, r, i);
// vector<int> ans = mo.process();

struct Mo {
    int n, sq, cur_ans;

    struct query {
        int l, r, idx, sq;
        query(int l, int r, int idx, int sq) : l(l), r(r), idx(idx), sq(sq) {}
        // Block sorting with Even/Odd optimization
        bool operator<(const query &oth) const {
            if (l / sq != oth.l / sq) return l / sq < oth.l / sq;
            return (l / sq) & 1 ? r < oth.r : r > oth.r;
        }
    };

    vector<query> Q;
    int curL, curR;

    Mo(int n, int sq) : n(n), sq(sq), cur_ans(0) {}

    void addQuery(int l, int r, int id) {
        Q.emplace_back(l, r, id, sq);
    }

    void add(int idx) {
        // TODO: Implement logic to ADD element at 'idx' to cur_ans
    }

    void remove(int idx) {
        // TODO: Implement logic to REMOVE element at 'idx' from cur_ans
    }

    void solve_query(int l, int r) {
        // Order of these while loops matters to prevent out-of-bounds indices!
        // Expand first, then shrink.
        while (curL > l) add(--curL);
        while (curR < r) add(++curR);
        while (curL < l) remove(curL++);
        while (curR > r) remove(curR--);
    }

    vector<int> process() {
        vector<int> rt(Q.size());
        sort(Q.begin(), Q.end());

        // DEFAULT IS 1-BASED INDEXING
        // CHANGE TO: curL = 0, curR = -1 for 0-BASED INDEXING
        curL = 1;
        curR = 0;
        cur_ans = 0;

        for (auto &it : Q) {
            solve_query(it.l, it.r);
            rt[it.idx] = cur_ans;
        }
        return rt;
    }
};