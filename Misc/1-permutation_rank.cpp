// O(N log N) permutation ranking & unranking via Factoradic + PBDS.
// Requires: #include <ext/pb_ds/assoc_container.hpp>, <ext/pb_ds/tree_policy.hpp>
//           using namespace __gnu_pbds;
template <typename T>
using o_set = tree<T, null_type, less<T>, rb_tree_tag, tree_order_statistics_node_update>;

// Decimal rank k (0 <= k < 20!) -> factoradic digits (MSB first)
vector<int> decimalToFactoradic(long long k) {
    vector<int> v;
    for (int i = 1; k > 0; k /= i, i++) v.push_back((int)(k % i));
    reverse(v.begin(), v.end());
    return v;
}

// Factoradic digits -> decimal rank (safe for v.size() <= 20)
long long factoradicToDecimal(const vector<int> &v) {
    long long ans = 0;
    int n = v.size();
    for (int i = 0, mul = n; i < n; i++, mul--)
        ans = ans * mul + v[i];
    return ans;
}

// Factoradic f -> 0-indexed permutation of [0..n-1]. Works for huge N (e.g. 10^5).
vector<int> getPerm(int n, const vector<int> &f) {
    int sz = f.size();
    assert(sz <= n);
    o_set<int> se;
    vector<int> p;
    p.reserve(n);
    for (int i = 0; i < n - sz; i++) p.push_back(i);
    for (int i = n - sz; i < n; i++) se.insert(i);
    for (int i = 0; i < sz; i++) {
        int nw = *se.find_by_order(f[i]);
        p.push_back(nw);
        se.erase(nw);
    }
    return p;
}

// 0-indexed k-th permutation of [0..n-1] (requires k < n! and k fits in long long)
vector<int> kthPerm(int n, long long k) {
    return getPerm(n, decimalToFactoradic(k));
}

// Permutation p (distinct elements) -> factoradic representation of its 0-based rank
vector<int> factoradicOrder(const vector<int> &p) {
    o_set<int> se;
    for (int x : p) se.insert(x);
    vector<int> fac;
    fac.reserve(p.size());
    for (int x : p) {
        fac.push_back((int)se.order_of_key(x));
        se.erase(x);
    }
    return fac;
}

// 0-based lexicographical rank of permutation p (safe for p.size() <= 20)
long long permOrder(const vector<int> &p) {
    return factoradicToDecimal(factoradicOrder(p));
}