// Min_25 筛：求 sum_{i=1..n} f(i)，f 为积性函数，f(1)=1。
// 需给出 f(p)=sum c_j*h_j(p)，其中 h_j 完全积性，并能 O(1) 计算
// H_j(x)=sum_{i=1..x} h_j(i)。power(p,e,q) 返回 f(p^e)，q=p^e。
// 例如求 phi 前缀：
// using Z=__int128;
// vector<Min25Term<Z>> terms={{1,[](ll p){return Z(p);},[](ll x){return Z(x)*(x+Z(1))/2;}},
//                            {-1,[](ll){return Z(1);},[](ll x){return Z(x);}}};
// auto ans=min25_sum<Z>(n,terms,[](ll p,int,ll q){return Z(q-q/p);});
// T 可以是 ModInt 或足够宽的整数。项数 d 为常数时，典型复杂度约 O(n^(3/4))，空间 O(sqrt(n))。
template <class T>
struct Min25Term {
    T coeff;
    function<T(ll)> value, prefix;
};

template <class T, class PrimePower>
T min25_sum(ll n, const vector<Min25Term<T>>& terms, PrimePower power) {
    assert(n >= 0);
    if (n < 2) return T(n);
    ll sq = ll(sqrtl(n));
    while (sq > n / sq)
        --sq;
    while (sq + 1 <= n / (sq + 1))
        ++sq;
    assert(sq < INT_MAX);
    vector<int> primes;
    vector<bool> composite(sq + 1);
    for (int p = 2; p <= sq; ++p)
        if (!composite[p]) {
            primes.push_back(p);
            for (ll i = 1LL * p * p; i <= sq; i += p)
                composite[i] = true;
        }
    vector<ll> quo;
    quo.reserve(size_t(sq) * 2);
    for (ll l = 1;;) {
        ll v = n / l;
        quo.push_back(v);
        if (v == 1) break;
        l = n / v + 1;
    }
    // 商从大到小；所有 1..sq 和 floor(n/i) 都能 O(1) 定位。
    auto id = [&](ll v) -> size_t {
        return v <= sq ? quo.size() - v : size_t(n / v - 1);
    };
    vector<T> prime_sum(quo.size(), T(0)), g(quo.size());
    for (const auto& h : terms) {
        for (size_t i = 0; i < quo.size(); ++i)
            g[i] = h.prefix(quo[i]) - T(1);
        for (int p : primes) {
            T before = g[id(p - 1)], hp = h.value(p);
            for (size_t i = 0; i < quo.size() && 1LL * p * p <= quo[i]; ++i)
                g[i] -= hp * (g[id(quo[i] / p)] - before);
        }
        for (size_t i = 0; i < quo.size(); ++i)
            prime_sum[i] += h.coeff * g[i];
    }
    vector<T> prefix(primes.size() + 1, T(0));
    for (size_t i = 0; i < primes.size(); ++i)
        prefix[i + 1] = prefix[i] + power(primes[i], 1, primes[i]);
    // 剩余因数的最小质因子下标至少为 start。先记质数，再枚举最小质因子的次数。
    auto sum = [&](auto&& self, ll x, size_t start) -> T {
        if (x <= 1 || (start && x <= primes[start - 1])) return T(0);
        T res = prime_sum[id(x)] - prefix[start];
        for (size_t i = start; i < primes.size(); ++i) {
            ll p = primes[i];
            if (p * p > x) break;
            ll q = p, limit = x / p;
            T current = power(p, 1, p);
            for (int e = 1; q <= limit; ++e, q *= p) {
                T next = power(p, e + 1, q * p);
                res += current * self(self, x / q, i + 1) + next;
                current = move(next);
            }
        }
        return res;
    };
    return T(1) + sum(sum, n, 0);
}

// !!!!! value 表示 h_j(p)，prefix 包括 i=1。各项中间值也须能由 T 表示。 !!!!
