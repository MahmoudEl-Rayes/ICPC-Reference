ll egcd(ll a, ll b, ll& x, ll& y) {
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
// Modular Inverse using EEA (Works even if modulo is NOT prime)
long long modInverse_EEA(long long a, long long m) {
    long long x, y;
    if (egcd(a, m, x, y) != 1) return -1; // No inverse exists
    return (x % m + m) % m;
}

void shift_solution(ll & x, ll & y, ll a, ll b,ll g, ll k) {
    x += k * b/g;
    y -= k * a/g;
    
}
// can be risky so use __int128 somtime 
bool LDE(ll a,ll b,ll c,ll &x,ll &y,ll &g) {
    if (a == 0 && b == 0) {
        g = 0; x = y = 0;
        return c == 0; // 0*x + 0*y = c has solutions iff c == 0
    }
     g=egcd(abs(a),abs(b),x,y);

    if (c%g) {
        return false;
    }
    x*=c/g;
    y*=c/g;
    if (a < 0) x = -x;
    if (b < 0) y = -y;
    return true;
}
bool crt(const pair<ll, ll> &p1, const pair<ll, ll> &p2, pair<ll, ll> &ans) {
    auto [m1, r1] = p1;
    auto [m2, r2] = p2;
 
    // Normalize remainders to [0, m - 1]
    r1 = (r1 % m1 + m1) % m1;
    r2 = (r2 % m2 + m2) % m2;
 
    ll x, y, g;
    if (!LDE(m1, -m2, r2 - r1, x, y, g)) {
        return false; // Contradictory congruences (No solution)
    }
 
    ll lcm = (m1 / g) * m2;
    ll mod = m2 / g;
 
    // Minimize x in [0, m2/g - 1]
    x = (x % mod + mod) % mod;
 
    // Calculate combined remainder R = m1 * x + r1 (using __int128 to prevent overflow)
    ll R = ((__int128)m1 * x + r1) % lcm;
    if (R < 0) R += lcm;
 
    ans = {lcm, R};
    return true;
}
 
// 5. Helper to solve a system of N congruences
bool crt_all(const vector<pair<ll, ll>> &eqs, pair<ll, ll> &ans) {
    if (eqs.empty()) return false;
    ans = eqs[0];
    ans.second = (ans.second % ans.first + ans.first) % ans.first;
    for (int i = 1; i < (int)eqs.size(); i++) {
        if (!crt(ans, eqs[i], ans)) {
            return false;
        }
    }
    return true;
}