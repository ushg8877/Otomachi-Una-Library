#pragma once
#include "seq-base.hpp"

// 系数按升幂给出，模运算的结果均规范到 [0,mod)。FPS 的 n 是保留项数。
namespace cp::seq {
namespace poly_detail {
using Poly = std::vector<int>;

inline int power(int a, int k, int p) {
    long long x = a, r = 1;
    for (; k; k >>= 1, x = x * x % p)
        if (k & 1) r = r * x % p;
    return int(r);
}

inline int inv(int a, int p) {
    long long x = a, y = p, u = 1, v = 0;
    while (y) {
        auto q = x / y;
        auto r = x % y;
        x = y;
        y = r;
        auto t = u - q * v;
        u = v;
        v = t;
    }
    if (x != 1) throw std::domain_error("coefficient is not invertible");
    return int((u % p + p) % p);
}

inline void check_mod(int p) {
    if (p < 2) throw std::invalid_argument("expected modulus >= 2");
}

template <class T>
int residue(const T& x, int p) {
    if constexpr (std::is_integral_v<T>) {
        if constexpr (std::is_signed_v<T>) {
            auto r = (__int128)x % p;
            return int(r < 0 ? r + p : r);
        } else
            return int(x % static_cast<unsigned>(p));
    } else
        return int(x.val() % static_cast<unsigned>(p));
}

template <class S>
Poly normalize(const S& s, int p) {
    check_mod(p);
    Poly a;
    a.reserve(s.size());
    for (auto x : s)
        a.push_back(residue(x, p));
    return a;
}

inline std::size_t padded(std::size_t need) {
    std::size_t n = 1;
    while (n < need) {
        if (n > std::numeric_limits<std::size_t>::max() / 2) throw std::length_error("transform too large");
        n *= 2;
    }
    return n;
}

inline void trim(Poly& a) {
    while (!a.empty() && !a.back())
        a.pop_back();
}

template <class V>
void bit_reverse(V& a) {
    for (std::size_t i = 1, j = 0; i < a.size(); ++i) {
        auto k = a.size() / 2;
        for (; j & k; k /= 2)
            j ^= k;
        j ^= k;
        if (i < j) std::swap(a[i], a[j]);
    }
}

inline void ntt(Poly& a, bool inverse, int p) {
    bit_reverse(a);
    for (int half = 1; half < int(a.size()); half *= 2) {
        int omega = power(3, (p - 1) / (2 * half), p);
        if (inverse) omega = inv(omega, p);
        for (int i = 0; i < int(a.size()); i += 2 * half) {
            long long w = 1;
            for (int j = 0; j < half; ++j, w = w * omega % p) {
                int x = a[i + j], y = int(w * a[i + j + half] % p);
                a[i + j] = x >= p - y ? x - (p - y) : x + y;
                a[i + j + half] = x >= y ? x - y : p - (y - x);
            }
        }
    }
    if (inverse) {
        long long scale = inv(int(a.size()), p);
        for (int& x : a)
            x = int(x * scale % p);
    }
}

inline Poly prime_mul(const Poly& a, const Poly& b, int p, int len) {
    auto transform = [&](const Poly& src) {
        Poly f(len);
        for (std::size_t i = 0; i < src.size(); ++i)
            f[i] = src[i] % p;
        ntt(f, false, p);
        return f;
    };
    auto f = transform(a);
    if (&a == &b) {
        for (int& x : f)
            x = int(1LL * x * x % p);
    } else {
        auto g = transform(b);
        for (int i = 0; i < len; ++i)
            f[i] = int(1LL * f[i] * g[i] % p);
    }
    ntt(f, true, p);
    f.resize(a.size() + b.size() - 1);
    return f;
}

inline Poly mul(const Poly& a, const Poly& b, int p) {
    if (a.empty() || b.empty()) return {};
    if (std::min(a.size(), b.size()) <= 16) {
        Poly c(a.size() + b.size() - 1);
        for (std::size_t i = 0; i < a.size(); ++i)
            for (std::size_t j = 0; j < b.size(); ++j)
                c[i + j] = int((c[i + j] + 1LL * a[i] * b[j]) % p);
        return c;
    }
    auto n = padded(a.size() + b.size() - 1);
    constexpr int A = 167772161, B = 469762049, C = 1224736769;
    if ((p == 998244353 || p == A || p == B || p == C) && (p - 1) % n == 0) return prime_mul(a, b, p, int(n));
    if (n > (1u << 24)) throw std::length_error("CRT-NTT length exceeds 2^24");
    // 系数非负且有上界。按实际需要选择一个、两个或三个 NTT 素数。
    const auto bound = __int128(std::min(a.size(), b.size())) * (p - 1) * (p - 1);
    auto x = prime_mul(a, b, A, int(n));
    if (bound < A) {
        for (int& v : x)
            v %= p;
        return x;
    }
    auto y = prime_mul(a, b, B, int(n));
    static const int ib = inv(A, B);
    auto low = [&](std::size_t i) {
        long long k = (y[i] - x[i] + B) * 1LL * ib % B;
        return x[i] + k * A;
    };
    if (bound < 1LL * A * B) {
        for (std::size_t i = 0; i < x.size(); ++i)
            x[i] = int(low(i) % p);
        return x;
    }
    auto z = prime_mul(a, b, C, int(n));
    static const int ic = inv(int(1LL * A * B % C), C);
    const long long scale = 1LL * A * B % p;
    for (std::size_t i = 0; i < x.size(); ++i) {
        long long v = low(i);
        long long t = (z[i] - v % C + C) * ic % C;
        x[i] = int((v + scale * t) % p);
    }
    return x;
}

inline Poly trunc_mul(const Poly& a, const Poly& b, int n, int p) {
    auto c = mul(a, b, p);
    c.resize(n);
    return c;
}

inline void check_n(int n) {
    if (n < 0) throw std::invalid_argument("negative series length");
}

inline Poly inverse(const Poly& a, int n, int p) {
    check_n(n);
    if (n == 0) return {};
    if (a.empty()) throw std::domain_error("zero series");
    Poly b{inv(a[0], p)};
    while (int(b.size()) < n) {
        int k = int(std::min<long long>(n, 2LL * b.size()));
        Poly prefix(a.begin(), a.begin() + std::min<std::size_t>(a.size(), k));
        auto e = trunc_mul(prefix, b, k, p);
        for (auto& x : e)
            if (x) x = p - x;
        e[0] = int((2LL + e[0]) % p);
        b = trunc_mul(b, e, k, p);
    }
    return b;
}

inline Poly logarithm(const Poly& a, int n, int p) {
    check_n(n);
    if (!n) return {};
    if (a.empty() || a[0] != 1) throw std::domain_error("log requires constant 1");
    Poly dif(std::min<std::size_t>(n, a.size()) - 1);
    for (int i = 0; i < int(dif.size()); ++i)
        dif[i] = int(1LL * (i + 1) * a[i + 1] % p);
    auto q = trunc_mul(dif, inverse(a, n - 1, p), n - 1, p);
    // 批量求逆只用一次扩展欧几里得；积是单位当且仅当各因子都是单位。
    Poly ans(n);
    ans[0] = 1;
    for (int i = 1; i < n; ++i)
        ans[i] = int(1LL * ans[i - 1] * i % p);
    long long scale = inv(ans.back(), p);
    for (int i = n - 1; i > 0; --i) {
        ans[i] = int(scale * ans[i - 1] % p * q[i - 1] % p);
        scale = scale * i % p;
    }
    ans[0] = 0;
    return ans;
}
} // namespace poly_detail

// FFT：浮点序列返回 long double，整数序列四舍五入到 long long。
// 系数过大时浮点误差可超过 0.5；需要严格模运算时使用 ntt_mul。O(N log N)。
template <class S, class R>
auto fft_mul(const S& a, const R& b) {
    using A = typename S::value_type;
    using B = typename R::value_type;
    using Out = std::conditional_t<std::is_integral_v<A> && std::is_integral_v<B>, long long, long double>;
    using C = std::complex<long double>;
    std::vector<Out> ans;
    if (a.empty() || b.empty()) return ans;
    auto n = poly_detail::padded(a.size() + b.size() - 1);
    std::vector<C> f(n), g(n);
    for (std::size_t i = 0; i < a.size(); ++i)
        f[i] = static_cast<long double>(a[i]);
    for (std::size_t i = 0; i < b.size(); ++i)
        g[i] = static_cast<long double>(b[i]);
    auto transform = [&](std::vector<C>& x, bool inverse) {
        poly_detail::bit_reverse(x);
        for (std::size_t h = 1; h < n; h *= 2) {
            long double angle = (inverse ? -1 : 1) * std::acos(-1.0L) / h;
            C step = std::polar(1.0L, angle);
            for (std::size_t i = 0; i < n; i += 2 * h) {
                C w = 1;
                for (std::size_t j = 0; j < h; ++j) {
                    C s = x[i + j], t = x[i + h + j] * w;
                    x[i + j] = s + t;
                    x[i + h + j] = s - t;
                    w *= step;
                }
            }
        }
    };
    transform(f, false);
    transform(g, false);
    for (std::size_t i = 0; i < n; ++i)
        f[i] *= g[i];
    transform(f, true);
    ans.resize(a.size() + b.size() - 1);
    for (std::size_t i = 0; i < ans.size(); ++i) {
        long double x = f[i].real() / n;
        if constexpr (std::is_integral_v<Out>) {
            x = std::round(x);
            if (x < -std::ldexp(1.0L, 63) || x >= std::ldexp(1.0L, 63))
                throw std::overflow_error("FFT coefficient out of range");
            ans[i] = static_cast<long long>(x);
        } else
            ans[i] = x;
    }
    return ans;
}

// 任意 2..INT_MAX 模数；常见 NTT 素数直接变换，其他模数按需做多模 CRT。
// 三模 CRT 支持补齐长度 <= 2^24，此范围内整数卷积系数小于三模乘积。
template <class S, class R>
auto ntt_mul(const S& a, const R& b, int mod = 998244353) {
    return poly_detail::mul(poly_detail::normalize(a, mod), poly_detail::normalize(b, mod), mod);
}

namespace poly_detail {
enum class BitOp { Or, And, Xor };

template <class T>
void bit_transform(std::vector<T>& a, BitOp op, bool inverse) {
    for (std::size_t k = 1; k < a.size(); k *= 2)
        for (std::size_t i = 0; i < a.size(); i += 2 * k)
            for (std::size_t j = 0; j < k; ++j) {
                T x = a[i + j], y = a[i + j + k];
                if (op == BitOp::Or) {
                    a[i + j + k] = inverse ? y - x : y + x;
                    continue;
                }
                if (op == BitOp::And) {
                    a[i + j] = inverse ? x - y : x + y;
                    continue;
                }
                if constexpr (std::is_integral_v<T>) {
                    auto u = (__int128)x + y, v = (__int128)x - y;
                    if (inverse) {
                        u /= 2;
                        v /= 2;
                    }
                    if (u < std::numeric_limits<T>::lowest() || u > std::numeric_limits<T>::max() ||
                        v < std::numeric_limits<T>::lowest() || v > std::numeric_limits<T>::max())
                        throw std::overflow_error("FWT coefficient out of range");
                    a[i + j] = T(u);
                    a[i + j + k] = T(v);
                } else {
                    a[i + j] = inverse ? (x + y) / T(2) : x + y;
                    a[i + j + k] = inverse ? (x - y) / T(2) : x - y;
                }
            }
}

template <class S, class R>
auto bit_convolve(const S& a, const R& b, BitOp op) {
    using T = typename S::value_type;
    if (a.empty() || b.empty()) return std::vector<T>{};
    auto n = padded(std::max(a.size(), b.size()));
    std::vector<T> x(a.begin(), a.end()), y(b.begin(), b.end());
    x.resize(n);
    y.resize(n);
    bit_transform(x, op, false);
    bit_transform(y, op, false);
    for (std::size_t i = 0; i < n; ++i)
        x[i] = x[i] * y[i];
    bit_transform(x, op, true);
    return x;
}
} // namespace poly_detail

// 位卷积，长度补到不小于两个输入的最小二次幂。整数中间结果须可表示；模域 XOR 要求 2 可逆。
template <class S, class R>
auto fwt_or(const S& a, const R& b) {
    return poly_detail::bit_convolve(a, b, poly_detail::BitOp::Or);
}

template <class S, class R>
auto fwt_and(const S& a, const R& b) {
    return poly_detail::bit_convolve(a, b, poly_detail::BitOp::And);
}

template <class S, class R>
auto fwt_xor(const S& a, const R& b) {
    return poly_detail::bit_convolve(a, b, poly_detail::BitOp::Xor);
}

template <class S>
auto poly_inv(const S& a, int n, int mod = 998244353) {
    return poly_detail::inverse(poly_detail::normalize(a, mod), n, mod);
}

template <class S>
auto poly_ln(const S& a, int n, int mod = 998244353) {
    return poly_detail::logarithm(poly_detail::normalize(a, mod), n, mod);
}

// Newton 倍增。exp 要求常数项 0，ln 要求常数项 1；两者都要求 1..n-1 在模数下可逆。
template <class S>
auto poly_exp(const S& a, int n, int mod = 998244353) {
    auto f = poly_detail::normalize(a, mod);
    poly_detail::check_n(n);
    if (!n) return std::vector<int>{};
    if (!f.empty() && f[0]) throw std::domain_error("exp requires constant 0");
    std::vector<int> b{1};
    while (int(b.size()) < n) {
        int k = int(std::min<long long>(n, 2LL * b.size()));
        auto e = poly_detail::logarithm(b, k, mod);
        for (int i = 0; i < k; ++i)
            e[i] = int(((i < int(f.size()) ? f[i] : 0) - e[i] + (long long)mod) % mod);
        e[0] = 1;
        b = poly_detail::trunc_mul(b, e, k, mod);
    }
    return b;
}

// 非负整数幂，含 0^0=1；O(M(n) log(k+1))。不要求模数为质数。
template <class S>
auto poly_pow(const S& a, std::uint64_t k, int n, int mod = 998244353) {
    auto f = poly_detail::normalize(a, mod);
    poly_detail::check_n(n);
    if (!n) return std::vector<int>{};
    if (int(f.size()) > n) f.resize(n);
    std::vector<int> ans{1};
    for (; k; k >>= 1) {
        if (k & 1) ans = poly_detail::trunc_mul(ans, f, n, mod);
        if (k > 1) f = poly_detail::trunc_mul(f, f, n, mod);
    }
    ans.resize(n);
    return ans;
}

// 返回 {商,余式}，零多项式表示为空；除式首项系数须为单位。
template <class S, class R>
auto poly_div_mod(const S& a, const R& b, int mod = 998244353) {
    using namespace poly_detail;
    auto f = normalize(a, mod), g = normalize(b, mod);
    trim(f);
    trim(g);
    if (g.empty()) throw std::domain_error("zero divisor");
    if (f.size() < g.size()) return std::make_pair(Poly{}, f);
    int k = int(f.size() - g.size() + 1);
    Poly rf(f.rbegin(), f.rbegin() + k), rg(g.rbegin(), g.rend());
    auto q = trunc_mul(rf, inverse(rg, k, mod), k, mod);
    std::reverse(q.begin(), q.end());
    auto sub = mul(q, g, mod);
    for (std::size_t i = 0; i < f.size(); ++i)
        f[i] = int((f[i] - sub[i] + (long long)mod) % mod);
    trim(f);
    return std::make_pair(q, f);
}

// O(n²)。在质数模下由前缀推得最短递推 c，a[i]=sum c[j]*a[i-1-j]。
template <class S>
auto berlekamp_massey(const S& src, int mod = 998244353) {
    auto a = poly_detail::normalize(src, mod);
    std::vector<int> cur{1}, prev{1};
    int len = 0, shift = 1, last = 1;
    for (int i = 0; i < int(a.size()); ++i) {
        long long d = a[i];
        for (int j = 1; j <= len; ++j)
            d = (d + 1LL * cur[j] * a[i - j]) % mod;
        if (!d) {
            ++shift;
            continue;
        }
        bool grow = 2LL * len <= i;
        std::vector<int> old;
        if (grow) old = cur;
        long long c = d * poly_detail::inv(last, mod) % mod;
        cur.resize(std::max(cur.size(), prev.size() + shift));
        for (int j = 0; j < int(prev.size()); ++j)
            cur[j + shift] = int((cur[j + shift] - c * prev[j] % mod + mod) % mod);
        if (grow) {
            len = i + 1 - len;
            prev = std::move(old);
            last = int(d);
            shift = 1;
        } else
            ++shift;
    }
    std::vector<int> out(len);
    for (int i = 0; i < len; ++i)
        out[i] = cur[i + 1] ? mod - cur[i + 1] : 0;
    return out;
}

// Bostan–Mori，第 k 项从 0 计；给定 d 阶递推及最少 d 项初值，O(M(d) log(k+1))。
template <class S, class R, class = decltype(std::declval<const R&>().size())>
int linear_recurrence_kth(const S& src, const R& coeff, std::uint64_t k, int mod = 998244353) {
    using namespace poly_detail;
    auto a = normalize(src, mod), c = normalize(coeff, mod);
    if (k < a.size()) return a[std::size_t(k)];
    if (a.size() < c.size()) throw std::invalid_argument("too few initial values");
    if (c.empty()) return 0;
    a.resize(c.size());
    Poly q(c.size() + 1);
    q[0] = 1;
    for (std::size_t i = 0; i < c.size(); ++i)
        q[i + 1] = c[i] ? mod - c[i] : 0;
    auto p = trunc_mul(a, q, int(c.size()), mod);
    while (k) {
        auto neg = q;
        for (std::size_t i = 1; i < neg.size(); i += 2)
            if (neg[i]) neg[i] = mod - neg[i];
        auto num = mul(p, neg, mod), den = mul(q, neg, mod);
        for (std::size_t i = 0; i < p.size(); ++i)
            p[i] = num[2 * i + (k & 1)];
        for (std::size_t i = 0; i < q.size(); ++i)
            q[i] = den[2 * i];
        k >>= 1;
    }
    return int(1LL * p[0] * inv(q[0], mod) % mod);
}

template <class S>
int linear_recurrence_kth(const S& a, std::uint64_t k, int mod = 998244353) {
    auto c = berlekamp_massey(a, mod);
    return linear_recurrence_kth(a, c, k, mod);
}
} // namespace cp::seq

namespace cp {
template <class T>
auto Sequence<T>::fft_mul(const Sequence& b) const {
    return seq::fft_mul(a, b.a);
}

template <class T>
auto Sequence<T>::ntt_mul(const Sequence& b, int mod) const {
    return seq::ntt_mul(a, b.a, mod);
}

template <class T>
auto Sequence<T>::fwt_or(const Sequence& b) const {
    return seq::fwt_or(a, b.a);
}

template <class T>
auto Sequence<T>::fwt_and(const Sequence& b) const {
    return seq::fwt_and(a, b.a);
}

template <class T>
auto Sequence<T>::fwt_xor(const Sequence& b) const {
    return seq::fwt_xor(a, b.a);
}

template <class T>
auto Sequence<T>::poly_inv(int n, int mod) const {
    return seq::poly_inv(a, n, mod);
}

template <class T>
auto Sequence<T>::poly_ln(int n, int mod) const {
    return seq::poly_ln(a, n, mod);
}

template <class T>
auto Sequence<T>::poly_exp(int n, int mod) const {
    return seq::poly_exp(a, n, mod);
}

template <class T>
auto Sequence<T>::poly_pow(unsigned long long k, int n, int mod) const {
    return seq::poly_pow(a, k, n, mod);
}

template <class T>
auto Sequence<T>::poly_div_mod(const Sequence& b, int mod) const {
    return seq::poly_div_mod(a, b.a, mod);
}

template <class T>
auto Sequence<T>::berlekamp_massey(int mod) const {
    return seq::berlekamp_massey(a, mod);
}

template <class T>
auto Sequence<T>::linear_recurrence_kth(unsigned long long k, int mod) const {
    return seq::linear_recurrence_kth(a, k, mod);
}

template <class T>
auto Sequence<T>::linear_recurrence_kth(const Sequence& coeff, unsigned long long k, int mod) const {
    return seq::linear_recurrence_kth(a, coeff.a, k, mod);
}
} // namespace cp
