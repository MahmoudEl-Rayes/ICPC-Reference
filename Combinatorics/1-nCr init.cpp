  const int N=1e5+5;
	ll fastpower(ll a, ll b, ll p) {
	    ll res = 1;
	    if (b == 0) {
	        return 1;
	    }
	    res = fastpower(a, b / 2, p);
	    res *= res;
	    res %= p;
	    if (b & 1) {
	        res *= a;
	    }
	    res %= p;
	    return res;
	}
vector<ll>fac(N, 1), inv(N);
void init() {
    for (int i = 1; i < N; i++) {
        (fac[i] = (fac[i-1] * i)) %= mod;
    }
    inv[N-1] = fastpower(fac[N-1], mod-2, mod);
    for (int i = N-2; i >= 0; i--) {
        inv[i] = (i+1) * inv[i+1] % mod;
    }
}

ll nCr(ll n, ll r) {
    ll ans = fac[n];
    ll in = (inv[r] * inv[n-r]) % mod;
    (ans *= in) %= mod;
    return ans;
}
/// ncr without mod   
ll nCr(int n ,int r ) {
    __int128 way=1;
    ll mi=min(r,n-r);
    int up=n;
    for (int i=1;i<=mi;i++) {
        way=((way*up)/i);
        up--;
    }
    return way;
}