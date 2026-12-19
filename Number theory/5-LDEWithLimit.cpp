const ll INF = (ll)1e18;

// Exact integer floor & ceil division (works for negative numbers and negative denominators!)
ll floor_div(ll a, ll b) {
    if (b < 0) a = -a, b = -b;
    return a / b - ((a % b != 0) && (a < 0));
}
ll ceil_div(ll a, ll b) {
    if (b < 0) a = -a, b = -b;
    return a / b + ((a % b != 0) && (a > 0));
}
struct LDE_Solver {
    ll a, b, c, g;
    ll x0, y0;       // One base solution
    ll step_x, step_y; // x(k) = x0 + k * step_x, y(k) = y0 + k * step_y
    ll min_k, max_k; // Valid range of k after applying bounds
    ll egcd(ll a, ll b, ll &x, ll &y) {
        x = 1, y = 0;
        ll x1 = 0, y1 = 1, a1 = a, b1 = b;
        while (b1) {
            ll q = a1 / b1;
            tie(x, x1) = make_tuple(x1, x - q * x1);
            tie(y, y1) = make_tuple(y1, y - q * y1);
            tie(a1, b1) = make_tuple(b1, a1 - q * b1);
        }
        return a1;
    }
    // Helper to constrain k such that: low <= base + k * step <= high
    bool apply_bound(ll base, ll step, ll low, ll high) {
        if (step == 0) {
            return (base >= low && base <= high);
        }
        ll k1, k2;
        if (step > 0) {
            k1 = (low <= -INF) ? -INF : ceil_div(low - base, step);
            k2 = (high >= INF) ?  INF : floor_div(high - base, step);
        } else {
            // Dividing by negative step flips low and high!
            k1 = (high >= INF) ? -INF : ceil_div(high - base, step);
            k2 = (low <= -INF) ?  INF : floor_div(low - base, step);
        }
        min_k = max(min_k, k1);
        max_k = min(max_k, k2);
        return min_k <= max_k;
    }

    // Solves a*x + b*y = c with min_x <= x <= max_x and min_y <= y <= max_y
    bool solve(ll _a, ll _b, ll _c,ll min_x = -INF, ll max_x = INF,ll min_y = -INF, ll max_y = INF) {
        a = _a; b = _b; c = _c;
        min_k = -INF; max_k = INF;
        // Edge case: 0*x + 0*y = c
        if (a == 0 && b == 0) {
            if (c != 0 || min_x > max_x || min_y > max_y) return false;
            x0 = min_x; y0 = min_y; step_x = 0; step_y = 0;
            min_k = max_k = 0;
            return true;
        }
        ll xg, yg;
        g = egcd(abs(_a), abs(_b), xg, yg);
        if (c % g != 0) return false;

        x0 = (ll)xg * (c / g);
        y0 = (ll)yg * (c / g);
        if (a < 0) x0 = -x0;
        if (b < 0) y0 = -y0;
        // General shift: x(k) = x0 + k * (b/g), y(k) = y0 - k * (a/g)
        step_x = b / g;
        step_y = -a / g;
        if (!apply_bound(x0, step_x, min_x, max_x)) return false;
        if (!apply_bound(y0, step_y, min_y, max_y)) return false;

        // If step_x == 0 and step_y == 0, clamp k to 0
        if (step_x == 0 && step_y == 0) min_k = max_k = 0;
        return min_k <= max_k;
    }
    ll x_at(ll k) const { return x0 + k * step_x; }
    ll y_at(ll k) const { return y0 + k * step_y; }
    ll count_solutions() const { return (min_k > max_k) ? 0 : (max_k - min_k + 1); }
};