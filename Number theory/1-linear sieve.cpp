// Complexity: O(N log log N)
// Computes the smallest prime factor (SPF) for every i in [2, N - 1].
vector<int> spf(N, 0);
void sieve() {
    for (int i = 2; i < N; i++) {
        spf[i] = i;
    }
    for (int i = 2; 1LL * i * i < N; i++) {
        if (spf[i] == i) {
            for (int j = i * i; j < N; j += i) {
                if (spf[j] == j) {
                    spf[j] = i;
                }
            }
        }
    }
}
// linear_sieve
// Complexity: O(N)
// Computes the smallest prime factor (spf) for every i in [2, N - 1]
// and stores all primes < N in `primes`.
vector<int> spf(N, 0);
vector<int> primes;

void linear_sieve() {
    for (int i = 2; i < N; i++) {
        if (spf[i] == 0) {
            spf[i] = i;
            primes.push_back(i);
        }
        for (int p : primes) {
            if (p > spf[i] || 1LL * i * p >= N) break;
            spf[i * p] = p;
        }
    }
}