using ll = long long;
const ll INF = 4e18; // ensure |m*x + b| < INF on [L0, R0]

struct Line {
    ll m = 0, b = -INF; int id = -1;
    ll operator()(ll x) const { return m * x + b; }
};
// Max query, arbitrary slopes/x, with rollback.
// Reset: tr.assign(1, {}); hist.clear();
// MIN: add({-m,-b,id}); ans = -query(x).first; (keep x!)
// [L0,R0] MUST cover all query x (keep tight to avoid m*x
// overflow at L0/R0).
// add: O(log C), add_seg: O(log^2 C), query: O(log C)
// rollback(s): O(changes since s)
struct LiChao {
    struct Node { Line ln; int l = 0, r = 0; };
    ll L0, R0;
    vector<Node> tr;
    vector<pair<int, Node>> hist;
    LiChao(ll l, ll r) : L0(l), R0(r), tr(1) {}
    pair<int, int> snap() const {
        return {(int)hist.size(), (int)tr.size()};
    }
    void rollback(pair<int, int> s) {
        while ((int)hist.size() > s.first) {
            auto [u, nd] = hist.back();
            hist.pop_back();
            tr[u] = nd;
        }
        tr.resize(s.second);
    }
    void add(Line nw, int u = 0, ll L = 0, ll R = -1) {
        if (R < L) L = L0, R = R0;
        while (true) {
            ll M = L + (R - L) / 2;
            if (nw(M) > tr[u].ln(M)) {
                hist.push_back({u, tr[u]});
                swap(tr[u].ln, nw);
            }
            if (L == R) break;
            if (nw(L) > tr[u].ln(L)) {
                if (!tr[u].l) {
                    hist.push_back({u, tr[u]});
                    tr[u].l = tr.size();
                    tr.push_back({nw}); break;
                }
                u = tr[u].l; R = M;
            } else if (nw(R) > tr[u].ln(R)) {
                if (!tr[u].r) {
                    hist.push_back({u, tr[u]});
                    tr[u].r = tr.size();
                    tr.push_back({nw}); break;
                }
                u = tr[u].r; L = M + 1;
            } else break;
        }
    }
    // Optional: add line only on [ql, qr] in O(log^2 C)
    void add_seg(ll ql, ll qr, Line nw,
                 int u = 0, ll L = 0, ll R = -1) {
        if (ql > qr) return;
        if (R < L) L = L0, R = R0;
        if (qr < L || R < ql) return;
        if (ql <= L && R <= qr) { add(nw, u, L, R); return; }
        ll M = L + (R - L) / 2;
        if (ql <= M) {
            if (!tr[u].l) {
                hist.push_back({u, tr[u]});
                tr[u].l = tr.size(); tr.push_back({});
            }
            add_seg(ql, qr, nw, tr[u].l, L, M);
        }
        if (qr > M) {
            if (!tr[u].r) {
                hist.push_back({u, tr[u]});
                tr[u].r = tr.size(); tr.push_back({});
            }
            add_seg(ql, qr, nw, tr[u].r, M + 1, R);
        }
    }
    pair<ll, int> query(ll x) const {
        pair<ll, int> res = {-INF, -1};
        ll L = L0, R = R0;
        for (int u = 0; ; ) {
            res = max(res, {tr[u].ln(x), tr[u].ln.id});
            if (L == R) break;
            ll M = L + (R - L) / 2;
            if (x <= M) {
                if (!tr[u].l) break;
                u = tr[u].l; R = M;
            } else {
                if (!tr[u].r) break;
                u = tr[u].r; L = M + 1;
            }
        }
        return res;
    }
};