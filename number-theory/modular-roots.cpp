// 先粘贴 number-theory/pollard-rho.cpp。全程支持无符号 64 位正模数。
namespace modular_roots_detail {
inline ull mul(ull a, ull b, ull m) {
    return (u128)a * b % m;
}

inline ull pow_mod(ull a, ull e, ull m) {
    ull r = 1 % m;
    for (; e; e >>= 1, a = mul(a, a, m))
        if (e & 1) r = mul(r, a, m);
    return r;
}
} // namespace modular_roots_detail

// 乘法阶，无逆元时返回 nullopt。例：multiplicative_order(2,7) 返回 3。
inline optional<ull> multiplicative_order(ull a, ull m) {
    assert(m >= 2);
    if (std::gcd(a, m) != 1) return nullopt;
    ull order = euler_phi(m);
    for (auto [p, e] : factorize(order)) {
        while (order % p == 0 && modular_roots_detail::pow_mod(a, order / p, m) == 1)
            order /= p;
    }
    return order;
}

// 求模 m 的最小正原根。m>=2，原根存在当且仅当 m 为 2、4、奇素数幂或其两倍。
inline optional<ull> primitive_root(ull m) {
    using namespace modular_roots_detail;
    assert(m >= 2);
    if (m == 2) return 1;
    if (m == 4) return 3;
    if (m % 4 == 0) return nullopt;
    ull q = (m % 2 == 0 ? m / 2 : m);
    auto ps = factor(q);
    if (ps.front() != ps.back()) return nullopt;
    ull phi = q / ps[0] * (ps[0] - 1);
    auto divisors = factor(phi);
    divisors.erase(unique(divisors.begin(), divisors.end()), divisors.end());
    for (ull g = 2; g < m; ++g)
        if (std::gcd(g, m) == 1) {
            bool ok = true;
            for (ull p : divisors)
                if (pow_mod(g, phi / p, m) == 1) {
                    ok = false;
                    break;
                }
            if (ok) return g;
        }
    return nullopt;
}

// Cipolla 求 x^2=a (mod p) 的较小非负根，p 为质数，无解返回 nullopt。
// 两根为 r 与 (p-r)%p。期望 O(log p) 次模乘。
inline optional<ull> Cipolla(ull a, ull p) {
    using namespace modular_roots_detail;
    assert(p >= 2);
    a %= p;
    if (p == 2 || a == 0) return a;
    if (p % 4 == 3) {
        ull root = pow_mod(a, p / 4 + 1, p);
        if (mul(root, root, p) != a) return nullopt;
        return min(root, p - root);
    }
    if (pow_mod(a, p / 2, p) != 1) return nullopt;
    static mt19937_64 rng(1145141919);
    ull b, d;
    do {
        b = uniform_int_distribution<ull>(0, p - 1)(rng);
        ull sq = mul(b, b, p);
        d = sq >= a ? sq - a : p - (a - sq);
    } while (pow_mod(d, p / 2, p) != p - 1);
    using Pair = pair<ull, ull>;
    auto product = [&](Pair x, Pair y) -> Pair {
        ull u = mul(x.first, y.first, p), v = mul(mul(x.second, y.second, p), d, p);
        ull z = mul(x.first, y.second, p), w = mul(x.second, y.first, p);
        return {ull((u128(u) + v) % p), ull((u128(z) + w) % p)};
    };
    Pair r{1, 0}, base{b, 1};
    for (ull e = p / 2 + 1; e; e >>= 1, base = product(base, base))
        if (e & 1) r = product(r, base);
    return min(r.first, p - r.first);
}

// !!!!! Cipolla 要求 p 为质数。primitive_root 支持复合模数。 !!!!
