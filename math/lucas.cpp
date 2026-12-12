// 小质数模组合数。例：Lucas cb(7); cb.C(23, 7) == 3。
// p 必须是质数。预处理 O(p) 时间和空间，单次查询 O(log_p n)。
// n、k 为非负 64 位整数。合数模用 math/composite-binomial.cpp。
struct Lucas {
private:
    int p;
    vector<int> fac, ifac;

public:
    explicit Lucas(int prime) : p(prime) {
        assert(p >= 2);
        fac.resize(p);
        ifac.resize(p);
        fac[0] = 1;
        for (int i = 1; i < p; ++i)
            fac[i] = 1LL * fac[i - 1] * i % p;
        // Wilson 定理给出 (p-1)! = -1，其逆元也是 -1。
        assert(fac[p - 1] == p - 1);
        ifac[p - 1] = p - 1;
        for (int i = p - 1; i > 0; --i)
            ifac[i - 1] = 1LL * ifac[i] * i % p;
    }

    int C(ull n, ull k) const {
        if (k > n) return 0;
        if (p == 2) return (n & k) == k;
        ll ans = 1;
        while (k) {
            int a = n % p, b = k % p;
            if (b > a) return 0;
            ans = ans * fac[a] % p * ifac[b] % p * ifac[a - b] % p;
            n /= p;
            k /= p;
        }
        return int(ans);
    }
};

// 单次查询不建表。每位只乘 min(b, a-b) 项，最后统一求一次逆元。
inline int lucas(ull n, ull k, int p) {
    assert(p >= 2);
    if (k > n) return 0;
    if (p == 2) return (n & k) == k;
    ll num = 1, den = 1;
    while (k) {
        int a = n % p, b = k % p;
        if (b > a) return 0;
        b = min(b, a - b);
        for (int i = 1; i <= b; ++i) {
            num = num * (a - i + 1) % p;
            den = den * i % p;
        }
        n /= p;
        k /= p;
    }
    for (int e = p - 2; e; e >>= 1) {
        if (e & 1) num = num * den % p;
        den = den * den % p;
    }
    return int(num);
}
