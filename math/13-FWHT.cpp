int add(int a, int b) {
  return (1LL * a + b) % mod;
}

int sub(int a, int b) {
  return ((1LL * a - b) % mod + mod) % mod;
}

ll poww(ll a, ll b) {
  ll ret = 1;
  a %= mod;
  while (b) {
    if (b & 1) ret = ret * a % mod;
    a = a * a % mod;
    b >>= 1;
  }
  return ret;
}

void fwht(vector<int> &a, int inv, int f) {
  int sz = a.size();
  for (int len = 1; 2 * len <= sz; len <<= 1) {
    for (int i = 0; i < sz; i += 2 * len) {
      for (int j = 0; j < len; j++) {
        int x = a[i + j];
        int y = a[i + j + len];

        if (f == 0) { // AND
          if (!inv) a[i + j] = y, a[i + j + len] = add(x, y);
          else a[i + j] = sub(y, x), a[i + j + len] = x;
        } else if (f == 1) { // OR
          if (!inv) a[i + j + len] = add(x, y);
          else a[i + j + len] = sub(y, x);
        } else { // XOR
          a[i + j] = add(x, y);
          a[i + j + len] = sub(x, y);
        }
      }
    }
  }
}

vector<int> mul(vector<int> a, vector<int> b, int f) { // 0: AND, 1: OR, 2: XOR
  int need = max(a.size(), b.size());
  if (need == 0) return {};
  int sz = 1;
  while (sz < need) sz <<= 1;
  a.resize(sz, 0);
  b.resize(sz, 0);

  fwht(a, 0, f);
  fwht(b, 0, f);
  vector<int> c(sz);
  for (int i = 0; i < sz; ++i) {
    c[i] = 1LL * a[i] * b[i] % mod;
  }
  fwht(c, 1, f);

  if (f == 2) { // Only XOR needs division by sz
    int sz_inv = poww(sz, mod - 2);
    for (int i = 0; i < sz; ++i) {
      c[i] = 1LL * c[i] * sz_inv % mod;
    }
  }
  return c;
}