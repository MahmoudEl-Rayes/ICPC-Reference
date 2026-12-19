

const ll mod = 1e9 + 7;
using Mat = vector<vector<ll>>;
Mat I(int n) {
    Mat ret(n, vector<ll>(n, 0.0));
    for (int i = 0; i < n; i++) {
        ret[i][i] = 1;
    }
    return ret;
}
Mat operator*(const Mat &a, const Mat &b) {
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

// Pass by value so caller's matrix isn't overwritten
Mat pow(Mat a, ll p) {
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
Mat operator+(const Mat &a, Mat &b) {
    int n = a.size();
    Mat c(n, vector<ll>(n, 0));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            c[i][j] = (a[i][j] + b[i][j]) % mod;
        }
    }
    return c;
}
// Returns {A^1 + A^2 + ... + A^k, A^k} in O(n^3 log k)
// For A^0 + A^1 + ... + A^k, use: running_sum(A, k).first + I(n)
pair<Mat, Mat> running_sum(Mat A, ll k) {
     if (k == 0) {
         return {Mat(A.size(), vector<ll>(A.size(), 0)), I(A.size())};
     }
    if (k == 1) return {A, A};
    pair<Mat, Mat> half = running_sum(A, k / 2);
    Mat Sk = half.first;
    Mat Ak = half.second;
    Mat A2k = Ak * Ak;
    Mat ss = Ak * Sk;
    Mat S2k = Sk + ss;
    if (k % 2 == 0) {
        return {S2k, A2k};
    } else {
        Mat A2k_plus_1 = A2k * A;
        Mat S2k_plus_1 = S2k + A2k_plus_1;
        return {S2k_plus_1, A2k_plus_1};
    }

}
