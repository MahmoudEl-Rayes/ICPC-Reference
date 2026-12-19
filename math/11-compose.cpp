// helper
vector<int> add(vector<int> &left, vector<int> &right) {
    vector<int> res(max(left.size(), right.size()));
    int n = res.size();
    for (int i = 0; i < n; i++) {
        res[i] += (i < left.size()) ? left[i] : 0;
        res[i] += (i < right.size()) ? right[i] : 0;
        if (res[i] >= mod) {
            res[i] -= mod;
        }
    }
    return res;
}
// to get p(q(x))  
vector<int> gg(int l, int r, int cur, vector<int> &a, vector<vector<int> > &pw) {
    if (l >= (int)a.size()) return {};
    if (r - l == 1) {
        return {a[l]};
    }
    int mid = (l + r) / 2;
    vector<int> left = gg(l, mid, cur - 1, a, pw);
    vector<int> right = gg(mid, r, cur - 1, a, pw);
    right = conv(pw[cur - 1], right);
    return add(left, right);
}
vector<int> compose( vector<int> &p, const vector<int> &q) {
    if (p.empty()) return {};
    int n = p.size();
    int K = 0;
    while ((1 << K) < n) K++;
    vector<vector<int>> pw(K);
    if (K > 0) {
        pw[0] = q;
        for (int i = 1; i < K; i++) {
            pw[i] = conv(pw[i - 1], pw[i - 1]);
        }
    }
    vector<int> res = gg(0, 1 << K, K, p, pw);
    if (res.empty()) return {0};
    return res;
}