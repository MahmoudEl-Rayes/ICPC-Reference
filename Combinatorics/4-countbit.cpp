// Count how many integers in [0, n] have bit k set (0-indexed).
// Overflow-safe for all long long n >= 0 and any k.
long long countBit(long long n, int k) {
    if (n < 0 || k < 0 || k >= 63) return 0;
    unsigned long long total = (unsigned long long)n + 1;
    unsigned long long full = total >> (k + 1);
    unsigned long long rem = total - (full << (k + 1));
    unsigned long long half = 1ULL << k;
    return (long long)((full << k) + (rem > half ? rem - half : 0));
}

// Count occurrences of bit k in [L, R] (requires 0 <= L <= R).
long long getBitsInRange(long long L, long long R, int k) {
    if (L > R) return 0;
    return countBit(R, k) - countBit(L - 1, k);
}