// Complexity: O(sqrt(N))
// Computes the sum of the sum of divisors from 1 to n modulo 1e9 + 7.
long long sumOfSumOfDivisors(long long n) {
    const long long MOD = 1e9 + 7;
    const long long TWO_MOD_INV = 500000004; // Modular inverse of 2 under 1e9 + 7

    auto total_sum = [&](long long start, long long end) {
        long long count = (end - start + 1) % MOD;
        long long sum = (start + end) % MOD;
        return (((count * sum) % MOD) * TWO_MOD_INV) % MOD;
    };

    long long total = 0, at = 1;
    while (at <= n) {
        long long add_amt = n / at;           // Current divisor count block value
        long long last_same = n / add_amt;    // Largest number sharing this block value
        long long range_sum = total_sum(at, last_same);
        total = (total + (add_amt % MOD) * range_sum) % MOD;
        at = last_same + 1;
    }
    return total;
}
