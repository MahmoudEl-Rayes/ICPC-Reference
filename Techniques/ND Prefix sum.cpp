// N-Dimensional Prefix Sum & SOS DP
// Sum Over Subsets (SOS DP) is an N-Dimensional Prefix Sum on a
// Boolean Hypercube (each dimension represents a bit: 0 or 1).
//
// Contents:
// 1. SOS DP (Subset Sum / ND Prefix Sum)
// 2. Superset Sum (ND Suffix Sum)
// 3. Inverse SOS DP (Recover original array / ND Difference Array)
// 4. General N-Dimensional Prefix Sum (For arbitrary grid sizes)

#include <iostream>
#include <vector>
using namespace std;

typedef long long ll;

// 1. SOS DP (Subset Sum)
// Computes F[mask] = sum(A[submask]) for all submasks of mask.
// Time Complexity: O(N * 2^N)
void compute_sos_dp(int N, vector<ll>& F) {
    // F is initially a copy of A (the original values)
    // N is the number of bits (dimensions)

    // VERY IMPORTANT: The dimension loop MUST be outside!
    for (int i = 0; i < N; ++i) { // Iterate over each dimension (bit)
        for (int mask = 0; mask < (1 << N); ++mask) {
            // If the i-th bit is ON, it can receive the sum from the state
            // where the i-th bit is OFF (its prefix in this dimension).
            if (mask & (1 << i)) {
                F[mask] += F[mask ^ (1 << i)];
            }
        }
    }
}

// 2. SUPERSET DP (Suffix Sum)
// Computes F[mask] = sum(A[supermask]) for all supermasks of mask.
// Time Complexity: O(N * 2^N)
void compute_superset_dp(int N, vector<ll>& F) {
    for (int i = 0; i < N; ++i) {
        for (int mask = (1 << N) - 1; mask >= 0; --mask) {
            // If the i-th bit is OFF, it can receive the sum from the state
            // where the i-th bit is ON (its suffix in this dimension).
            if (!(mask & (1 << i))) {
                F[mask] += F[mask ^ (1 << i)];
            }
        }
    }
}

// 3. INVERSE SOS DP (Mobius Inversion / Difference Array)
// Recovers the original array A if you are given the prefix sum array F.
// Time Complexity: O(N * 2^N)
void compute_inverse_sos_dp(int N, vector<ll>& A) {
    // A initially contains the prefix sums (F)
    for (int i = 0; i < N; ++i) {
        for (int mask = 0; mask < (1 << N); ++mask) {
            // Opposite of SOS DP: subtract instead of add
            if (mask & (1 << i)) {
                A[mask] -= A[mask ^ (1 << i)];
            }
        }
    }
}

// 4. GENERAL N-DIMENSIONAL PREFIX SUM
// For a D-dimensional grid with dimension lengths L[0], L[1], ...,
// build prefix sums dimension by dimension in O(D * Total_Elements).
//
// void general_nd_prefix_sum() {
//     // Concept only - implementation depends on how you flatten your grid
//     for (int dim = 0; dim < D; ++dim) { // For each dimension
//         for (int i = 0; i < Total_Elements; ++i) {
//             // If 'i' has a previous element along the current 'dim'
//             // let 'prev_i' be the index of that previous element
//             // Grid[i] += Grid[prev_i];
//         }
//     }
// }
