// Bidirectional 2D coordinate conversions (integer-safe via scaling by 2)
pair<ll, ll> manhattan_to_chebyshev(ll x, ll y) {
    return {x + y, x - y};
}

// Returns scaled Manhattan coordinates: true Manhattan distance = scaled_dist / 2
pair<ll, ll> chebyshev_to_manhattan_scaled(ll u, ll v) {
    return {u + v, u - v};
}

// Checks whether an integer Chebyshev point (u, v) maps back to an integer Manhattan point
bool is_valid_integer_inverse(ll u, ll v) {
    return ((u ^ v) & 1) == 0;
}

// Maximum pairwise Manhattan distance in 2D in O(N)
ll max_manhattan_2d(const vector<pair<ll, ll>>& pts) {
    ll min_u = LLONG_MAX, max_u = LLONG_MIN;
    ll min_v = LLONG_MAX, max_v = LLONG_MIN;
    for (auto [x, y] : pts) {
        auto [u, v] = manhattan_to_chebyshev(x, y);
        min_u = min(min_u, u);
        max_u = max(max_u, u);
        min_v = min(min_v, v);
        max_v = max(max_v, v);
    }
    return max(max_u - min_u, max_v - min_v);
}

// Maximum pairwise Manhattan distance in d dimensions in O(N * 2^(d-1))
ll max_manhattan_kd(const vector<vector<ll>>& pts, int d) {
    int half_masks = 1 << (d - 1);
    vector<ll> mn(half_masks, LLONG_MAX), mx(half_masks, LLONG_MIN);
    for (const auto& p : pts) {
        for (int mask = 0; mask < half_masks; mask++) {
            ll val = p[0]; // fix sign of first coordinate as +1
            for (int bit = 0; bit < d - 1; bit++) {
                if ((mask >> bit) & 1) val += p[bit + 1];
                else val -= p[bit + 1];
            }
            mn[mask] = min(mn[mask], val);
            mx[mask] = max(mx[mask], val);
        }
    }
    ll ans = 0;
    for (int mask = 0; mask < half_masks; mask++) {
        ans = max(ans, mx[mask] - mn[mask]);
    }
    return ans;
}