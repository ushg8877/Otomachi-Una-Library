////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/pollard-rho.cpp
//
////////////////////////////////////////////////////////////////
using ull = unsigned long long;
using u128 = __uint128_t;

inline ull rho_gcd(ull x, ull y) {
    // Stein's Algorithm
    if (!x || !y) return x | y;
    int c = __builtin_ctzll(x | y);
    x >>= __builtin_ctzll(x), y >>= __builtin_ctzll(y);
    while (x != y) {
        if (x < y) swap(x, y);
        x -= y;
        x >>= __builtin_ctzll(x);
    }
    return y << c;
}

namespace rho_detail {
// 对奇模数 n<2^62，所有中间余数都允许落在 [0,2n)，从而省去每次乘法后的归一化。
// 更大模数直接做 128 位取模，避免 Montgomery 累加超过 128 位。
struct Arithmetic {
    ull mod, neg_inv, one, square_r;
    bool wide;

    explicit Arithmetic(ull n) : mod(n), neg_inv(n & 3), one(1), square_r(1), wide(n >= (1ULL << 62)) {
        if (wide) return;
        for (int i = 0; i < 5; ++i)
            neg_inv *= 2 - mod * neg_inv;
        neg_inv = -neg_inv;
        one = -mod % mod;
        square_r = -u128(mod) % mod;
    }

    ull reduce(u128 x) const {
        if (wide) return x % mod;
        return (x + u128(ull(x) * neg_inv) * mod) >> 64;
    }

    ull mul(ull a, ull b) const { return reduce(u128(a) * b); }

    ull decode(ull x) const {
        if (wide) return x;
        x = reduce(x);
        return x >= mod ? x - mod : x;
    }

    ull power(ull a, ull e) const {
        ull result = one, base = wide ? a : mul(a, square_r);
        while (e) {
            if (e & 1) result = mul(result, base);
            e >>= 1;
            if (e) base = mul(base, base);
        }
        return result;
    }
};
} // namespace rho_detail

bool is_prime(ull n) {
    if (n < 2) return false;
    for (ull p : {2, 3, 5}) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    const rho_detail::Arithmetic ring(n);
    // n-1=d*2^s；底数的 d 次幂为 1，或逐次平方途中出现 -1，则通过本轮。
    int s = __builtin_ctzll(n - 1);
    ull d = (n - 1) >> s;
    auto passes = [&](ull base) {
        if (base == 0) return true;
        ull x = ring.power(base, d), value = ring.decode(x);
        if (value == 1 || value == n - 1) return true;
        for (int i = 1; i < s; ++i) {
            x = ring.mul(x, x);
            if (ring.decode(x) == n - 1) return true;
        }
        return false;
    };
    if (n < 4759123141ULL) {
        for (unsigned a : {2, 7, 61})
            if (!passes(a % n)) return false;
    } else {
        for (unsigned a : {2, 325, 9375, 28178, 450775, 9780504, 1795265022})
            if (!passes(a % n)) return false;
    }
    return true;
}

ull pollard_rho(ull n) {
    assert(n >= 2);
    for (unsigned p : {2, 3, 5, 7})
        if (n % p == 0) return p;
    if (is_prime(n)) return n;
    const rho_detail::Arithmetic ring(n);
    static thread_local mt19937_64 rng;
    auto distance = [](ull x, ull y) {
        return x >= y ? x - y : y - x;
    };
    auto attempt = [&]() -> ull {
        ull c = rng() % (n - 1) + 1, y = rng() % (n - 1) + 1;
        auto advance = [&](ull x) {
            return ring.reduce(u128(x) * x + c);
        };
        // Brent 倍增。每批只做一次 gcd，Montgomery 因子与 n 互质，不影响 gcd。
        for (ull length = 1; length; length <<= 1) {
            ull x = y, batch = min(length, 128ULL);
            for (ull i = 0; i < length; i += batch) {
                ull previous = y, product = ring.one;
                for (ull j = 0; j < batch; ++j) {
                    y = advance(y);
                    product = ring.mul(product, distance(y, x));
                }
                ull g = rho_gcd(product, n);
                if (g == 1) continue;
                if (g < n) return g;
                // 一批中混入多个因子或碰撞，逐个回放；整环碰撞时重选参数。
                for (ull j = 0; j < batch; ++j) {
                    previous = advance(previous);
                    g = rho_gcd(distance(previous, x), n);
                    if (g > 1) return g;
                }
            }
        }
        return n;
    };
    for (;;) {
        ull d = attempt();
        if (d < n) return d;
    }
}

// factor 返回有重复的升序质因子，factorize 返回 {质数,指数}。
// 先剥离小质因子，避免对每个小因子重复进行素性测试。
vector<ull> factor(ull x) {
    assert(x >= 1);
    vector<ull> ans;
    for (unsigned p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37})
        while (x % p == 0) {
            ans.push_back(p);
            x /= p;
        }
    auto split = [&](auto&& self, ull v) -> void {
        if (v == 1) return;
        ull d = pollard_rho(v);
        if (d == v) {
            ans.push_back(v);
            return;
        }
        self(self, d);
        self(self, v / d);
    };
    split(split, x);
    sort(ans.begin(), ans.end());
    return ans;
}

vector<pair<ull, int>> factorize(ull x) {
    vector<pair<ull, int>> powers;
    for (ull p : factor(x)) {
        if (powers.empty() || powers.back().first != p) powers.emplace_back(p, 0);
        ++powers.back().second;
    }
    return powers;
}

ull euler_phi(ull x) {
    ull value = x;
    for (auto [p, e] : factorize(x))
        value = value / p * (p - 1);
    return value;
}

// 全部正约数，升序；支持 1..ULLONG_MAX。
vector<ull> divisors(ull n) {
    auto powers = factorize(n);
    size_t count = 1;
    for (auto [p, e] : powers)
        count *= e + 1;
    vector<ull> ans{1};
    ans.reserve(count);
    for (auto [p, e] : powers) {
        size_t base = ans.size();
        ull q = 1;
        for (int j = 0; j < e; ++j) {
            q *= p;
            for (size_t k = 0; k < base; ++k)
                ans.push_back(ans[k] * q);
        }
    }
    sort(ans.begin(), ans.end());
    return ans;
}

// end for number-theory/pollard-rho.cpp
/////////////////////////
