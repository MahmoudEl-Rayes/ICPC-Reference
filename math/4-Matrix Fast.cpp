/**
 * @brief Strassen's Algorithm for Matrix Multiplication (Fully Optimized)
 * @details A divide-and-conquer approach to multiply matrices in sub-cubic time.
 * Reduces 8 recursive multiplications to 7.
 *
 * --- WHEN TO USE THIS ---
 * ONLY use this when N is massive (e.g., N >= 700) and the problem strictly
 * requires sub-cubic time. For N <= 500, standard O(N^3) is faster due to
 * CPU cache locality and zero memory allocation overhead.
 *
 * --- CRITICAL OPTIMIZATIONS INCLUDED ---
 * 1. Power of 2 Padding: Strassen's split logic requires N to be a perfect
 *    power of 2. The `strassen_multiply` wrapper automatically finds the next
 *    power of 2, pads the matrices with zeroes, multiplies them, and extracts
 *    the exact NxN answer. You do not need to pad it yourself!
 *
 * 2. Modulo Arithmetic: Fully supports matrix multiplication under a modulo.
 *    The `sub` function safely handles C++ negative modulo behavior
 *    (`if (ans < 0) ans += MOD`).
 *
 * 3. The Crossover Threshold: Recursively splitting down to 1x1 matrices
 *    causes a Memory Limit Exceeded / Time Limit Exceeded due to millions of
 *    vector allocations. The threshold stops Strassen at N <= 64 and switches
 *    to the standard O(N^3) algorithm, massively speeding up execution.
 *
 * Time Complexity: O(N^2.81)
 * Space Complexity: O(N^2 log N)
 *
 * @usage
 * int n = 500;
 * matrix A(n, vector<long long>(n, ...));
 * matrix B(n, vector<long long>(n, ...));
 * matrix C = strassen_multiply(A, B, n); // Automatically pads and multiplies
 */

#include <iostream>
#include <vector>
using namespace std;

typedef vector<vector<long long>> matrix;

const long long MOD = 1e9 + 7; // Change based on problem requirements
const int CROSSOVER = 64;      // Threshold to switch to standard multiplication

// Splits a matrix 'a' into 4 equal quadrants
void split(const matrix &a, matrix &a11, matrix &a12, matrix &a21, matrix &a22) {
    int n = a.size() / 2;
    for (int i = 0; i < n; i++) {
        a11.push_back(vector<long long>());
        a12.push_back(vector<long long>());
        a21.push_back(vector<long long>());
        a22.push_back(vector<long long>());
        for (int j = 0; j < n; j++) {
            a11[i].push_back(a[i][j]);
            a12[i].push_back(a[i][j + n]);
            a21[i].push_back(a[i + n][j]);
            a22[i].push_back(a[i + n][j + n]);
        }
    }
}

// Combines 4 equal quadrants back into a single matrix
matrix combine(matrix &a11, matrix &a12, matrix &a21, matrix &a22) {
    int n = a11.size();
    matrix a(2 * n, vector<long long>(2 * n));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            a[i][j] = a11[i][j];
            a[i][j + n] = a12[i][j];
            a[i + n][j] = a21[i][j];
            a[i + n][j + n] = a22[i][j];
        }
    }
    return a;
}

// Standard Matrix Addition (with Modulo)
matrix add(const matrix &a, const matrix &b) {
    int n = a.size();
    matrix c(n, vector<long long>(n));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            c[i][j] = (a[i][j] + b[i][j]) % MOD;
    return c;
}

// Standard Matrix Subtraction (with Safe Negative Modulo)
matrix sub(const matrix &a, const matrix &b) {
    int n = a.size();
    matrix c(n, vector<long long>(n));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            c[i][j] = (a[i][j] - b[i][j]) % MOD;
            if (c[i][j] < 0) c[i][j] += MOD; // Negative modulo protection
        }
    }
    return c;
}

// Standard O(N^3) Multiplication (Used as Base Case for Crossover)
matrix standard_mul(const matrix &a, const matrix &b) {
    int n = a.size();
    matrix c(n, vector<long long>(n, 0));
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < n; k++) {
            for (int j = 0; j < n; j++) {
                c[i][j] = (c[i][j] + a[i][k] * b[k][j]) % MOD;
            }
        }
    }
    return c;
}

// Strassen's Recursive Multiplication
matrix mul(const matrix &a, const matrix &b) {
    // Optimization: Stop deep recursion and switch to standard mult
    if (a.size() <= CROSSOVER) {
        return standard_mul(a, b);
    }

    matrix p, q, r, s, t, u, v, a11, a12, a21, a22, b11, b12, b21, b22, c11, c12, c21, c22;

    split(a, a11, a12, a21, a22);
    split(b, b11, b12, b21, b22);

    // The 7 magical Strassen multiplications
    p = mul(add(a11, a22), add(b11, b22));
    q = mul(add(a21, a22), b11);
    r = mul(a11, sub(b12, b22));
    s = mul(a22, sub(b21, b11));
    t = mul(add(a11, a12), b22);
    u = mul(sub(a21, a11), add(b11, b12));
    v = mul(sub(a12, a22), add(b21, b22));

    // Constructing the target quadrants
    c11 = add(sub(add(p, s), t), v);
    c12 = add(r, t);
    c21 = add(q, s);
    c22 = add(sub(add(p, r), q), u);

    return combine(c11, c12, c21, c22);
}

// Wrapper Function: Handles Power of 2 padding automatically
matrix strassen_multiply(const matrix &A, const matrix &B, int original_n) {
    // 1. Find the next power of 2
    int p2 = 1;
    while (p2 < original_n) p2 *= 2;

    // 2. Pad matrices with zeroes
    matrix padded_A(p2, vector<long long>(p2, 0));
    matrix padded_B(p2, vector<long long>(p2, 0));

    for (int i = 0; i < original_n; i++) {
        for (int j = 0; j < original_n; j++) {
            padded_A[i][j] = A[i][j];
            padded_B[i][j] = B[i][j];
        }
    }

    // 3. Perform Strassen Multiplication
    matrix padded_C = mul(padded_A, padded_B);

    // 4. Extract the exact original_n x original_n answer
    matrix C(original_n, vector<long long>(original_n, 0));
    for (int i = 0; i < original_n; i++) {
        for (int j = 0; j < original_n; j++) {
            C[i][j] = padded_C[i][j];
        }
    }

    return C;
}

int main() {
    // Fast I/O is mandatory for massive matrix problems
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);

    int n;
    if (!(cin >> n)) return 0;

    // 1. Initialize NxN matrices
    matrix A(n, vector<long long>(n));
    matrix B(n, vector<long long>(n));

    // 2. Read Matrix A
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            cin >> A[i][j];
        }
    }

    // 3. Read Matrix B
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            cin >> B[i][j];
        }
    }

    // 4. Call the Strassen wrapper function
    // It automatically handles the power of 2 padding, the recursion,
    // and extracts the exact NxN answer.
    matrix C = strassen_multiply(A, B, n);

    // 5. Print the resulting Matrix C
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            cout << C[i][j] << (j == n - 1 ? "" : " ");
        }
        cout << "\n";
    }

    return 0;
}