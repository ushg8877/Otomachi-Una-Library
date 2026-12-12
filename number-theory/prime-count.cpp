////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/prime-count.cpp
//
////////////////////////////////////////////////////////////////
struct Prime_Count {
    ll n = 0;
    int m = 0;
    vector<int> f{0};
    vector<ll> g{0};
    Prime_Count() = default;

    explicit Prime_Count(ll n) { setN(n); }

    void set() { setN(0); }

    // Precompute pi(floor(n/i)); O(n^(3/4)/log n) time, O(sqrt(n)) space.
    void setN(ll _n) {
        assert(_n >= 0);
        n = _n;
        ll k = sqrtl(n);
        while (k && k > n / k)
            k--;
        while (k + 1 <= n / (k + 1))
            k++;
        assert(k < INT_MAX);
        m = k;
        f.resize(m + 1);
        g.resize(m + 1);
        f[0] = g[0] = 0;
        for (int i = 1; i <= m; i++)
            f[i] = i - 1, g[i] = n / i - 1;
        for (int p = 2; p <= m; p++)
            if (f[p] != f[p - 1]) {
                int c = f[p - 1], r = min<ll>(m, n / (1ll * p * p)), l = min(r, m / p);
                for (int i = 1; i <= l; i++)
                    g[i] -= g[i * p] - c;
                ll q = n / p;
                for (int i = l + 1; i <= r; i++)
                    g[i] -= f[q / i] - c;
                int i = m;
                for (int q = m / p; q >= p; q--) {
                    int d = f[q] - c;
                    while (i >= q * p)
                        f[i--] -= d;
                }
            }
    }

    // 判断能否直接查询，避免把任意 x 当成整除分块的端点。
    bool supports(ll x) const { return 0 <= x && x <= n && (x <= m || n / (n / x) == x); }

    // return the number of primes <=x in O(1); x=floor(n/i), or x=0.
    ll query(ll x) const {
        assert(0 <= x && x <= n);
        if (x <= m) return f[x];
        ll k = n / x;
        assert(n / k == x);
        return g[k];
    }
};

// end for number-theory/prime-count.cpp
/////////////////////////
// !!!!! Call setN(N) first; query only x=floor(N/i) or 0. !!!!
