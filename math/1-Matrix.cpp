const int mod = 1'000'000'007;
using Mat = vector<vector<ll>>;
Mat I(int n) {
    Mat ret(n, vector<ll>(n, 0.0));
    for (int i = 0; i < n; i++) {
        ret[i][i] = 1;
    }
    return ret;
}
Mat operator*(Mat &a, Mat &b) {
    int n = a.size();
    Mat c(n, vector<ll>(n, 0));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            for (int k = 0; k < n; k++) {
                (c[i][j] += a[i][k] * b[k][j]) %= mod;
            }
        }
    }
    return c;
}
Mat pow(Mat &a, ll p) {
    Mat ret = I(a.size());
    while (p) {
        if (p & 1) {
            ret = ret * a;
        }
        a = a * a;
        p >>= 1ll;
    }
    return ret;
}


// for query 
using Vec = vector<ll>;

// Matrix * Column Vector in O(n^2)
Vec operator*(const Mat &a, const Vec &v) {
    int n = a.size(), m = v.size();
    Vec res(n, 0);
    for (int i = 0; i < n; i++) {
        ll sum = 0;
        for (int j = 0; j < m; j++) {
            if (!v[j]) continue;
            sum = (sum + a[i][j] * v[j]) % mod;
        }
        res[i] = sum;
    }
    return res;
}

// Precomputes A^(2^b) for multiple queries on the SAME transition matrix A
// Precomp: O(n^3 log K) | Query: O(n^2 log K) | Memory: O(n^2 log K)
struct MatQuery {
    int n, LOG;
    vector<Mat> P; // P[b] = A^(2^b)

    // max_k = maximum exponent k you will query (e.g. 1e18 -> LOG = 60)
    MatQuery(const Mat &A, ll max_k) : n(A.size()) {
        LOG = 1;
        while ((1LL << LOG) <= max_k) LOG++;
        P.resize(LOG);
        P[0] = A;
        for (int b = 1; b < LOG; b++) {
            P[b] = P[b - 1] * P[b - 1];
        }
    }

    // Returns A^k * v in O(n^2 log k)
    Vec apply(Vec v, ll k) const {
        for (int b = 0; k > 0; b++, k >>= 1) {
            if (k & 1) v = P[b] * v;
        }
        return v;
    }

    // Returns single entry (A^k)[r][c] in O(n^2 log k)
    // Tip: for paths from u -> v when A[u][v] = edges, call entry(u, v, k)
    ll entry(int r, int c, ll k) const {
        Vec v(n, 0);
        v[c] = 1;
        return apply(v, k)[r];
    }
};