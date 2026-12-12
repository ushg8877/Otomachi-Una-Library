// 先粘贴 number-theory/modular-arithmetic.cpp。CRT 和 exCRT 均返回 COE，
// 其中 .r 是最小非负解，.M 是周期；无解时 .empty() 为真。周期须能用 ll 表示。
// exgcd(a,b) 返回 {g,x,y}，ax+by=g>=0。用 128 位兼容 LLONG_MIN。
inline tuple<__int128, __int128, __int128> exgcd(ll a, ll b) {
    __int128 r = a, s = b, x = 1, y = 0, u = 0, v = 1;
    while (s) {
        __int128 q = r / s;
        tie(r, s) = make_tuple(s, r - q * s);
        tie(x, u) = make_tuple(u, x - q * u);
        tie(y, v) = make_tuple(v, y - q * v);
    }
    if (r < 0) return {-r, -x, -y};
    return {r, x, y};
}

inline COE exCRT(const vector<pair<ll, ll>>& equations) {
    COE ans;
    for (auto [r, m] : equations) {
        ans += COE(r, m);
        if (ans.empty()) break;
    }
    return ans;
}

// 每个式子为 {余数,模数}，CRT 要求模数两两互质，exCRT 也支持不互质。
inline COE CRT(const vector<pair<ll, ll>>& equations) {
    return exCRT(equations);
}

namespace discrete_log_detail {
inline ll norm(ll a, ll m) {
    a %= m;
    return a < 0 ? a + m : a;
}

inline ll mul(ll a, ll b, ll m) {
    return ll((__int128)a * b % m);
}
} // namespace discrete_log_detail

// 返回满足 a^x=b (mod m) 的最小非负 x，无解返回 -1。约定 a^0=1。
// BSGS 要求 gcd(a,m)=1；exBSGS 适用于所有 m>=1。期望时间及空间 O(sqrt(m))。
inline ll BSGS(ll a, ll b, ll m) {
    using namespace discrete_log_detail;
    assert(m > 0);
    a = norm(a, m);
    b = norm(b, m);
    if (b == 1 % m) return 0;
    assert(std::gcd(a, m) == 1);
    // 单位的任意次幂都是单位，先排掉无解情形，避免建立大表。
    if (std::gcd(b, m) != 1) return -1;
    ll step = ll(sqrtl(m));
    while ((__int128)step * step < m)
        ++step;
    unordered_map<ll, ll> small;
    small.reserve(min(step, 65536LL));
    ll v = 1;
    for (ll j = 0; j < step; ++j) {
        auto inserted = small.emplace(v, j);
        if (v == b) return j;
        if (!inserted.second) return -1;
        v = mul(v, a, m);
    }
    ll shift = inv(v, m);
    for (ll i = 1; i <= m / step + 1; ++i) {
        b = mul(b, shift, m);
        auto it = small.find(b);
        if (it != small.end()) {
            __int128 x = (__int128)i * step + it->second;
            return x <= LLONG_MAX ? ll(x) : -1;
        }
    }
    return -1;
}

inline ll exBSGS(ll a, ll b, ll m) {
    using namespace discrete_log_detail;
    assert(m > 0);
    a = norm(a, m);
    b = norm(b, m);
    ll coeff = 1 % m, shift = 0;
    for (ll d; (d = std::gcd(a, m)) > 1; ++shift) {
        if (b == coeff) return shift;
        if (b % d) return -1;
        b /= d;
        m /= d;
        coeff = mul(coeff, a / d, m);
    }
    ll tail = BSGS(a, mul(b, inv(coeff, m), m), m);
    return tail < 0 ? -1 : shift + tail;
}

// !!!!! 正模数。BSGS 的表大小和模数平方根有关，大模数请先估算内存。 !!!!
