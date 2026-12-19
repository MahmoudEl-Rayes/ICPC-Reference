using ll = long long;
struct Line {
    ll m, b; int id;
    ll operator()(ll x) const { return m * x + b; }
};
// dp[i] = c[i] + max/min(m[j] * x[i] + b[j])
// Goal| m ord | add(m,b) |qry(a)| True Ans | mono if
// MAX |  inc  | ( m,  b) | ( x) |  best( x)| x non-dec
// MAX |  dec  | (-m,  b) | (-x) |  best(-x)| x non-inc
// MIN |  dec  | (-m, -b) | ( x) | -best( x)| x non-dec
// MIN |  inc  | ( m, -b) | (-x) | -best(-x)| x non-inc
// Reset: h.clear(); head = 0; (must query non-empty hull)
struct CHT { // Max query, non-decreasing slopes
    vector<Line> h;
    int head = 0;
    static bool bad(const Line &a, const Line &b, const Line &c) {
        return (__int128)(b.b - c.b) * (b.m - a.m)
            <= (__int128)(a.b - b.b) * (c.m - b.m);
    }
    
    void add(ll m, ll b, int id = -1) {
        Line nw{m, b, id};
        if (!h.empty() && h.back().m == m) {
            if (b <= h.back().b) return;
            h.pop_back();
        }
        while (h.size() >= 2 && bad(h[h.size() - 2], h.back(), nw))
            h.pop_back();
        h.push_back(nw);
        head = min(head, (int)h.size() - 1);
    }

    // O(1) amortized: requires non-decreasing query x
    Line query_mono(ll x) {
        while (head + 1 < (int)h.size() && h[head](x) <= h[head + 1](x))
            head++;
        return h[head];
    }
    // O(log N): arbitrary query x (do not mix with query_mono)
    Line query_bs(ll x) const {
        int lo = 0, hi = (int)h.size() - 1;
        while (lo < hi) {
            int mid = (lo + hi) >> 1;
            if (h[mid](x) <= h[mid + 1](x)) lo = mid + 1;
            else hi = mid;
        }
        return h[lo];
    }
};