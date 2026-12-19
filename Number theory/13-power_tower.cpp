// Euler's totient phi(n) in O(sqrt(n))
long long getPhi(long long n) {
    long long res = n;
    for (long long i = 2; i * i <= n; i++) {
        if (n % i == 0) {
            while (n % i == 0) n /= i;
            res -= res / i;
        }
    }
    if (n > 1) res -= res / n;
    return res;
}

// Clamps x to x if x < m, else (x % m + m) for generalized Euler's theorem
long long modClamp(__int128 x, long long m) {
    return x < m ? (long long)x : (long long)(x % m + m);
}

long long powClamp(long long base, long long exp, long long m) {
    long long res = 1;
    base = modClamp(base, m);
    while (exp > 0) {
        if (exp & 1) res = modClamp((__int128)res * base, m);
        if (exp > 1) base = modClamp((__int128)base * base, m);
        exp >>= 1;
    }
    return res;
}

long long powerTowerRec(long long a, long long h, long long m) {
    if (h == 0) return modClamp(1, m);
    if (a == 0) return (h & 1) ? 0 : modClamp(1, m);
    if (h == 1) return modClamp(a, m);
    if (m == 1) return 1;
    long long phi = getPhi(m);
    long long e = powerTowerRec(a, h - 1, phi);
    return powClamp(a, e, m);
}

// Computes a^(a^(...)) (h times) mod m for a >= 0, h >= 0, m >= 1.
// Complexity: O(sqrt(m)) (chain of phi(m) hits 1 in O(log m) steps).
long long solveTetration(long long a, long long h, long long m) {
    return powerTowerRec(a, h, m) % m;
}