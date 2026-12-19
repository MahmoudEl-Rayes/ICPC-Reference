// Minimal Non-Negative Big Integer (Base 10^9)
// Handles arbitrary-precision non-negative integers with O(L) string parsing (9 digits/limb).
// Use when values exceed unsigned long long / __int128 (e.g., combinatorics, DP, big products).
//
// Indexing & Bounds:
// - Limbs stored little-endian in base 10^9 (v[0] = least significant 9 digits; 0 has empty v).
// - Non-negative integers ONLY (no sign handling, no subtraction).
//
// Complexity:
// - String parse: O(L), where L = string length.
// - Add (+): O(max(N, M)), Mul (*): O(N * M), Div (/= int): O(N), where N, M = ceil(L / 9).
// - Space: O(N) limbs.
//
// Usage:
//   BigInt a(string("12345678901234567890"));
//   BigInt b(987654321);
//   a = a + b;            // No += or *=; use a = a + b, a = a * b
//   a = a * b;
//   a /= 2;               // Division by positive 32-bit int ONLY
//   cout << a << "\n";
//
// Traps & Tips:
// - Write BigInt a(string("123")), NOT BigInt a = "123" (const char* -> string -> BigInt is 2 conversions).
// - Only < and == are defined; write (b < a) for a > b, !(b < a) for a <= b.
// - Division supports only (BigInt /= int) with a > 0 (a <= INT_MAX is overflow-safe in long long).
// - Passing a negative long long or leading '-' string is unsupported (UB / wrong limbs).
struct BigInt {
    vector<int> v;
    static const int BASE = 1e9;

    BigInt(long long val = 0) {
        while (val) v.push_back(val % BASE), val /= BASE;
    }

    // O(L) String Constructor (Parses 9 digits at a time)
    BigInt(string s) {
        for (int i = s.size(); i > 0; i -= 9) {
            if (i < 9) v.push_back(stoi(s.substr(0, i)));
            else v.push_back(stoi(s.substr(i - 9, 9)));
        }
        while (!v.empty() && !v.back()) v.pop_back();
    }

    bool operator<(const BigInt &o) const {
        if (v.size() != o.v.size()) return v.size() < o.v.size();
        for (int i = v.size() - 1; i >= 0; --i)
            if (v[i] != o.v[i]) return v[i] < o.v[i];
        return false;
    }

    bool operator==(const BigInt &o) const { return v == o.v; }

    BigInt operator+(const BigInt &o) const {
        BigInt res;
        int carry = 0;
        for (int i = 0; i < max(v.size(), o.v.size()) || carry; ++i) {
            if (i < v.size()) carry += v[i];
            if (i < o.v.size()) carry += o.v[i];
            res.v.push_back(carry % BASE);
            carry /= BASE;
        }
        return res;
    }

    BigInt operator*(const BigInt &o) const {
        BigInt res;
        if (v.empty() || o.v.empty()) return res;
        res.v.assign(v.size() + o.v.size(), 0);
        for (int i = 0; i < v.size(); ++i) {
            long long carry = 0;
            for (int j = 0; j < o.v.size() || carry; ++j) {
                carry += res.v[i + j] + 1LL * v[i] * (j < o.v.size() ? o.v[j] : 0);
                res.v[i + j] = carry % BASE;
                carry /= BASE;
            }
        }
        while (!res.v.empty() && !res.v.back()) res.v.pop_back();
        return res;
    }

    BigInt& operator/=(int a) {
        long long carry = 0;
        for (int i = v.size() - 1; i >= 0; --i) {
            long long cur = v[i] + carry * BASE;
            v[i] = cur / a;
            carry = cur % a;
        }
        while (!v.empty() && !v.back()) v.pop_back();
        return *this;
    }

    friend ostream& operator<<(ostream &out, const BigInt &a) {
        if (a.v.empty()) return out << 0;
        out << a.v.back();
        for (int i = a.v.size() - 2; i >= 0; --i)
            out << setfill('0') << setw(9) << a.v[i];
        return out;
    }
};