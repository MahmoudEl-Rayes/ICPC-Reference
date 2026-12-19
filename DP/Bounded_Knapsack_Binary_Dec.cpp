// ============================================================================
// Bounded Knapsack via Binary Decomposition
// ============================================================================
// When to use:
//   - Maximize total value with total weight <= W given N item types, where
//     type i has weight W[i], value V[i], and bounded supply K[i].
//   - Reduces O(W * sum(K_i)) naive DP to O(W * sum(log2(min(K_i, W / W_i)))).
//   - If N * W is tight and log(K_i) is too slow, use Monotonic Queue Knapsack
//     in O(N * W).
//
// Complexities (W = capacity, K_i = supply of item type i):
//   - boundedKnapsack: O(W * sum(log2(min(K_i, W / W_i))))
//   - Space:           O(W + sum(log2(K_i)))
//
// Indexing & Traps:
//   - Arrays W, V, K are 0-based of length n.
//   - Zero-weight items (W[i] == 0): if V[i] > 0 and K[i] > 0, take all K[i]
//     copies directly in O(1) to avoid division by zero in W / W[i].
//   - Capping cnt = min(K[i], w / W[i]) guarantees every bundle weight fits
//     in 32-bit int (<= w); bundle values use ll (1LL * V[i] * num).
//   - dp[j] tracks max value for weight AT MOST j. For EXACT weight w, init
//     dp to -INF with dp[0] = 0 and guard `if (dp[j - weight] != -INF)`.
// ============================================================================

// Problem: Given knapsack capacity `w` and n item types (weight W[i],
//          value V[i], supply K[i]), find the maximum achievable total value.
// Idea: Bundle each item's usable supply cnt = min(K[i], w / W[i]) into powers
//       of two (1, 2, 4, ..., remainder). Any integer in [0..cnt] is a subset
//       sum of these O(log cnt) bundles, reducing to standard 0/1 knapsack.
// Traps: Skip K[i] <= 0 or W[i] < 0 or W[i] > w. Handle W[i] == 0 separately
//        (add 1LL * K[i] * V[i] when V[i] > 0). Use ll for binary base and
//        bundle value to prevent 32-bit overflow.
// Complexity: Time O(W * sum(log(min(K_i, W / W_i)))), Space O(W).
ll boundedKnapsack(int w, const vector<int> &W, const vector<int> &V, const vector<int> &K) {
    if (w < 0) return 0;
    int n = (int)min(W.size(), min(V.size(), K.size()));

    // 1. Binary Splitting Phase
    vector<pair<int, ll>> all;
    ll zero_bonus = 0;

    for (int i = 0; i < n; i++) {
        if (K[i] <= 0 || W[i] < 0) continue;
        if (W[i] == 0) {
            if (V[i] > 0) zero_bonus += 1LL * K[i] * V[i];
            continue;
        }
        if (W[i] > w) continue;

        int cnt = min(K[i], w / W[i]); // Cannot use more than w / W[i] copies
        for (ll base = 1; cnt > 0; base <<= 1) {
            int num = (int)min(base, (ll)cnt);
            // Push {Bundled Weight, Bundled Value}
            all.emplace_back(W[i] * num, 1LL * V[i] * num);
            cnt -= num;
        }
    }

    // 2. Standard 0/1 Knapsack Phase
    vector<ll> dp(w + 1, 0); // dp[j] = Max value for weight <= j

    for (auto &val : all) {
        int weight = val.first;
        ll value = val.second;

        // Loop backwards so each bundle is used at most once
        for (int j = w; j >= weight; j--) {
            dp[j] = max(dp[j], dp[j - weight] + value);
        }
    }

    return dp[w] + zero_bonus;
}

int main() {
    int w = 10;
    vector<int> W = {2, 3, 5, 0};
    vector<int> V = {3, 5, 8, 2};
    vector<int> K = {3, 2, 1, 4};

    cout << "Max value (capacity 10): " << boundedKnapsack(w, W, V, K) << "\n";
    return 0;
}
