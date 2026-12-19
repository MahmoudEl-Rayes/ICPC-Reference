// Fast segmented mod-30 wheel sieve (Min_25). Returns all primes <= N in ~0.5s for N = 1e9.
// Bounds: N <= 2e9 (note: storing primes up to 1e9 uses ~204 MB; stream instead if ML = 256 MB).
vector<int> sieve(const int N, const int Q = 17, const int L = 1 << 15) {
    if (N < 2) return {};
    static const int rs[] = {1, 7, 11, 13, 17, 19, 23, 29};
    struct P {
        int p, pos[8];
        P(int p) : p(p) {}
    };
    auto approxCount = [](int n) -> int {
        return n > 60184 ? n / (log(n) - 1.1) : max(1.0, n / (log(n) - 1.11)) + 1;
    };

    const int v = sqrt(N), vv = sqrt(v);
    vector<bool> isp(v + 1, true);
    for (int i = 2; i <= vv; ++i)
        if (isp[i])
            for (int j = i * i; j <= v; j += i) isp[j] = false;

    const int rsize = approxCount(N + 30);
    vector<int> primes = {2, 3, 5};
    int psize = 3;
    primes.resize(rsize);

    vector<P> sprimes;
    size_t pbeg = 0;
    int prod = 1;
    for (int p = 7; p <= v; ++p) {
        if (!isp[p]) continue;
        if (p <= Q) prod *= p, ++pbeg, primes[psize++] = p;
        P pp(p);
        for (int t = 0; t < 8; ++t) {
            int j = (p <= Q) ? p : p * p;
            while (j % 30 != rs[t]) j += p << 1;
            pp.pos[t] = j / 30;
        }
        sprimes.push_back(pp);
    }

    vector<unsigned char> pre(prod, 0xFF);
    for (size_t pi = 0; pi < pbeg; ++pi) {
        const auto &pp = sprimes[pi];
        for (int t = 0; t < 8; ++t) {
            const unsigned char m = ~(1 << t);
            for (int i = pp.pos[t]; i < prod; i += pp.p) pre[i] &= m;
        }
    }

    const int block_size = (L + prod - 1) / prod * prod;
    vector<unsigned char> block(block_size);
    const int M = (N + 29) / 30;

    for (int beg = 0; beg < M; beg += block_size) {
        int len = min(block_size, M - beg);
        for (int i = 0; i < len; i += prod)
            copy(pre.begin(), pre.end(), block.data() + i);
        if (beg == 0) block[0] &= 0xFE;

        for (size_t pi = pbeg; pi < sprimes.size(); ++pi) {
            auto &pp = sprimes[pi];
            const int p = pp.p;
            for (int t = 0; t < 8; ++t) {
                int i = pp.pos[t];
                const unsigned char m = ~(1 << t);
                for (; i < len; i += p) block[i] &= m;
                pp.pos[t] = i - len;
            }
        }
        for (int i = 0; i < len; ++i) {
            int base = (beg + i) * 30;
            for (int m = block[i]; m > 0; m &= m - 1)
                primes[psize++] = base + rs[__builtin_ctz(m)];
        }
    }
    assert(psize <= rsize);
    while (psize > 0 && primes[psize - 1] > N) --psize;
    primes.resize(psize);
    return primes;
}
// Usage: auto primes = sieve(1000000000);