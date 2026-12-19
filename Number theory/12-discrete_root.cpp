#include <bits/stdc++.h>
using namespace std;

using ll = long long;

// ============================================================================
// 1. Modular Exponentiation
// ============================================================================
// Solves: Computes (a^b) mod m in O(log b) time, handling negative bases and
//         preventing 64-bit multiplication overflow via __int128.
// Returns:
//   - 0                         if mod == 1.
//   - 1                         if b == 0 and mod > 1.
//   - r in [0, mod - 1]         such that r ≡ a^b (mod m), otherwise.
ll powmod(ll a, ll b, ll mod) {
    ll res = 1 % mod;
    a %= mod;
    if (a < 0) a += mod;
    while (b > 0) {
        if (b & 1) res = (__int128)res * a % mod;
        a = (__int128)a * a % mod;
        b >>= 1;
    }
    return res;
}

// ============================================================================
// 2. Euler's Totient Function
// ============================================================================
// Solves: Computes φ(n), the count of integers x in [1, n] with gcd(x, n) == 1,
//         in O(sqrt(n)) time.
// Returns:
//   - 1                         if n == 1.
//   - n - 1                     if n is prime.
//   - φ(n)                      for any positive integer n >= 1.
ll get_phi(ll n) {
    ll res = n;
    for (ll i = 2; i * i <= n; ++i) {
        if (n % i == 0) {
            while (n % i == 0) n /= i;
            res -= res / i;
        }
    }
    if (n > 1) res -= res / n;
    return res;
}

// ============================================================================
// 3. Distinct Prime Factorization
// ============================================================================
// Solves: Finds all unique prime divisors of x in O(sqrt(x)) time.
// Returns:
//   - Empty vector {}           if x <= 1.
//   - Sorted vector<ll>         containing the distinct prime factors of x.
vector<ll> get_prime_factors(ll x) {
    vector<ll> fact;
    for (ll i = 2; i * i <= x; ++i) {
        if (x % i == 0) {
            fact.push_back(i);
            while (x % i == 0) x /= i;
        }
    }
    if (x > 1) fact.push_back(x);
    return fact;
}

// ============================================================================
// 4. Primitive Root Verification
// ============================================================================
// Solves: Checks whether r is a primitive root modulo n (i.e., the smallest
//         positive k with r^k ≡ 1 (mod n) is k = φ(n)), given precomputed
//         phi = get_phi(n) and phi_factors = get_prime_factors(phi).
// Returns:
//   - true                      if r is a primitive root modulo n (for n >= 2).
//   - false                     if r ≡ 0 (mod n), gcd(r, n) != 1, or r has a
//                               smaller multiplicative order dividing φ(n).
bool is_primitive_root(ll r, ll n, ll phi, const vector<ll>& phi_factors) {
    r = (r % n + n) % n;
    if (r == 0 || gcd(r, n) != 1) return false;
    for (ll p : phi_factors) {
        if (powmod(r, phi / p, n) == 1)
            return false;
    }
    return true;
}

// ============================================================================
// 5. Smallest Primitive Root Finder
// ============================================================================
// Solves: Finds the smallest primitive root modulo n (a generator of the
//         multiplicative group modulo n) after verifying Gauss's existence
//         condition: n in {1, 2, 4, p^k, 2*p^k} for an odd prime p and k >= 1.
// Returns:
//   - 0                         if n == 1.
//   - 1                         if n == 2.
//   - 3                         if n == 4.
//   - g in [2, n - 1]           the smallest primitive root modulo n, if one exists.
//   - -1                        if no primitive root exists modulo n.
ll find_primitive_root(ll n) {
    if (n == 1) return 0;
    if (n == 2) return 1;
    if (n == 4) return 3;

    ll temp = n;
    if (temp % 2 == 0) temp /= 2;
    if (temp % 2 == 0) return -1;
    for (ll i = 3; i * i <= temp; i += 2) {
        if (temp % i == 0) {
            while (temp % i == 0) temp /= i;
            if (temp > 1) return -1;
            break;
        }
    }

    ll phi = get_phi(n);
    vector<ll> fact = get_prime_factors(phi);
    for (ll res = 2; res <= n; ++res) {
        if (is_primitive_root(res, n, phi, fact))
            return res;
    }
    return -1;
}

// ============================================================================
// 6. Discrete Logarithm (Extended Baby-Step Giant-Step)
// ============================================================================
// Solves: Finds the smallest non-negative integer x >= 0 such that:
//             a^x ≡ b (mod m)
//         Works for arbitrary m >= 1, including when gcd(a, m) != 1, in
//         O(sqrt(m)) time. Treats 0^0 ≡ 1 (mod m).
// Returns:
//   - 0                         if m == 1 or b ≡ 1 (mod m).
//   - x >= 0                    the smallest non-negative integer satisfying
//                               a^x ≡ b (mod m).
//   - -1                        if no solution exists.
ll discrete_log(ll a, ll b, ll m) {
    if (m == 1) return 0;
    a = (a % m + m) % m;
    b = (b % m + m) % m;
    ll k = 1, add = 0, g;

    while ((g = gcd(a, m)) > 1) {
        if (b == k) return add;
        if (b % g != 0) return -1;
        b /= g;
        m /= g;
        ++add;
        k = (__int128)k * (a / g) % m;
    }

    if (b == k % m) return add;

    ll n = sqrt(m) + 1;
    ll an = 1;
    for (ll i = 0; i < n; ++i)
        an = (__int128)an * a % m;

    unordered_map<ll, ll> baby;
    baby.reserve(n + 1);
    for (ll q = 0, cur = b; q <= n; ++q) {
        baby[cur] = q;
        cur = (__int128)cur * a % m;
    }

    for (ll p = 1, cur = k; p <= n; ++p) {
        cur = (__int128)cur * an % m;
        if (baby.count(cur)) {
            return n * p - baby[cur] + add;
        }
    }
    return -1;
}

// ============================================================================
// 7. Discrete k-th Root
// ============================================================================
// Solves: Finds all integers x in [0, n - 1] such that:
//             x^k ≡ a (mod n)
//         for k >= 0, assuming n is prime (or has a primitive root with
//         gcd(a, n) == 1 when a % n != 0).
// Returns:
//   - {0}                       if a ≡ 0 (mod n) and k > 0 (for prime n).
//   - Empty vector {}           if a ≡ 0 (mod n) and k == 0, if n has no
//                               primitive root, or if no solution exists.
//   - Sorted vector<ll>         containing all gcd(k, φ(n)) distinct solutions
//                               x in [0, n - 1] when a ≢ 0 (mod n).
vector<ll> discrete_root(ll k, ll a, ll n) {
    a = (a % n + n) % n;
    if (a == 0) {
        if (k == 0) return {};
        return {0};
    }

    ll g = find_primitive_root(n);
    if (g == -1) return {};

    ll phi = get_phi(n);
    ll A = powmod(g, k, n);
    ll y0 = discrete_log(A, a, n);
    if (y0 == -1) return {};

    ll d = gcd(k, phi);
    ll step = phi / d;
    vector<ll> roots;
    roots.reserve(d);

    for (ll i = 0; i < d; ++i) {
        ll y = (y0 + i * step) % phi;
        roots.push_back(powmod(g, y, n));
    }
    sort(roots.begin(), roots.end());
    return roots;
}