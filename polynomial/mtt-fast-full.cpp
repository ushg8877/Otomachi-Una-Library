////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/mtt-fast-full.cpp
//
////////////////////////////////////////////////////////////////
template <unsigned _M>
struct ModInt {
    static_assert(_M == 0 || (1 < _M && _M <= INT_MAX));
    static inline conditional_t<_M == 0, unsigned, const unsigned> MOD = _M ? _M : 1000000007;
    static inline unsigned long long NEG_INV_M = -1ULL / MOD;
    static void setM(unsigned m);
    unsigned x;

    constexpr ModInt() : x(0) {}

    constexpr ModInt(unsigned y) : x(y % MOD) {}

    constexpr ModInt(int y) : x((y %= static_cast<int>(MOD)) < 0 ? y + MOD : y) {}

    constexpr ModInt(unsigned long long y) : x(y % MOD) {}

    constexpr ModInt(long long y) : x((y %= static_cast<long long>(MOD)) < 0 ? y + MOD : y) {}

    constexpr ModInt(long y) : ModInt((long long)y) {}

    constexpr ModInt(unsigned long y) : ModInt((unsigned long long)y) {}

    constexpr ModInt(__int128 y) : ModInt((long long)(y % MOD)) {}

    constexpr ModInt(__uint128_t y) : ModInt((unsigned)(y % MOD)) {}

    static constexpr unsigned mod() { return MOD; }

    constexpr unsigned val() const { return x; }

    // y must already be in [0,MOD); skips reduction.
    static constexpr ModInt raw(unsigned y) {
        assert(y < MOD);
        ModInt a;
        a.x = y;
        return a;
    }

    ModInt& operator+=(const ModInt& a) {
        x += a.x;
        if (x >= MOD) x -= MOD;
        return *this;
    }

    ModInt& operator-=(const ModInt& a) {
        x -= a.x;
        if (x >= MOD) x += MOD;
        return *this;
    }

    ModInt& operator*=(const ModInt& a) {
        unsigned long long v = (unsigned long long)x * a.x;
        if constexpr (_M)
            x = v % MOD;
        else {
            unsigned long long q = (__uint128_t)NEG_INV_M * v >> 64, r = v - q * MOD;
            x = r - MOD * (r >= MOD);
        }
        return *this;
    }

    ModInt& operator/=(const ModInt& a) { return (*this) *= a.inv(); }

    friend bool operator==(const ModInt& a, const ModInt& b) { return a.x == b.x; }

    friend bool operator!=(const ModInt& a, const ModInt& b) { return a.x != b.x; }

    explicit operator bool() const { return x != 0; }

    bool operator!() const { return x == 0; }

    // 合数模下可用 try_inv() 判定是否可逆。普通除法仍要求除数可逆。
    optional<ModInt> try_inv() const {
        unsigned a = MOD, b = x;
        long long y = 0, z = 1;
        while (b) {
            unsigned q = a / b;
            a -= q * b;
            swap(a, b);
            y -= q * z;
            swap(y, z);
        }
        if (a != 1) return nullopt;
        return raw(y < 0 ? y + MOD : y);
    }

    ModInt inv() const {
        auto res = try_inv();
        assert(res);
        return *res;
    }

    template <class I = long long>
    ModInt pow(I k) const {
        static_assert(is_integral_v<I> && sizeof(I) <= 8);
        unsigned long long e = k;
        ModInt a = *this, b = 1;
        if constexpr (is_signed_v<I>)
            if (k < 0) {
                a = a.inv();
                e = 0 - e;
            }
        while (e) {
            if (e & 1) b *= a;
            e >>= 1;
            if (e) a *= a;
        }
        return b;
    }

    ModInt& operator++() {
        if (++x == MOD) x = 0;
        return *this;
    }

    ModInt& operator--() {
        if (!x) x = MOD;
        --x;
        return *this;
    }

    ModInt operator++(int) {
        ModInt a = *this;
        ++*this;
        return a;
    }

    ModInt operator--(int) {
        ModInt a = *this;
        --*this;
        return a;
    }

    ModInt operator+() const { return *this; }

    ModInt operator-() const {
        ModInt a;
        a.x = (x ? MOD - x : 0u);
        return a;
    }

    friend ModInt operator+(ModInt a, const ModInt& b) { return a += b; }

    friend ModInt operator-(ModInt a, const ModInt& b) { return a -= b; }

    friend ModInt operator*(ModInt a, const ModInt& b) { return a *= b; }

    friend ModInt operator/(ModInt a, const ModInt& b) { return a /= b; }

    friend istream& operator>>(istream& i, ModInt& x) {
        ll y;
        if (i >> y) x = ModInt(y);
        return i;
    }

    friend ostream& operator<<(ostream& o, const ModInt& x) {
        o << x.x;
        return o;
    }
};

////////////////////////////////////////////////////////////////////
// Basic function, fac, ifac, binom
// init(n) prepares fac / ifac / iv through n
using mint = ModInt<0>;
const unsigned& MOD = mint::MOD;

struct poly : vector<mint> {
    using vector<mint>::vector;
    using vector<mint>::operator=;
    poly() = default;

    poly(const vector<mint>& f) : vector<mint>(f) {}

    poly(vector<mint>&& f) noexcept : vector<mint>(move(f)) {}

    bool operator==(const poly& g) const { return size() == g.size() && equal(begin(), end(), g.begin()); }

    bool operator!=(const poly& g) const { return !(*this == g); }

    // Return f(x), O(size()); an empty polynomial is zero.
    mint operator()(mint x) const {
        mint ans = 0;
        for (int i = (int)size() - 1; i >= 0; i--)
            ans = ans * x + (*this)[i];
        return ans;
    }
};

using Poly = poly;
vector<mint> fac{1}, ifac{1}, iv{0, 1};

// 2<=mod<=INT_MAX; clears fac / ifac / iv and invalidates old values.
template <unsigned _M>
void ModInt<_M>::setM(unsigned m) {
    static_assert(_M == 0, "only the target modulus can change");
    assert(1 < m && m <= INT_MAX);
    MOD = m;
    NEG_INV_M = -1ULL / m;
    fac.assign(1, 1);
    ifac.assign(1, 1);
    ::iv = {0, 1};
}

// Prepare factorials through n; requires gcd(n!,MOD)=1.
void init(int n = 0) {
    assert(0 <= n && (unsigned)n < MOD);
    int m = fac.size();
    if (n < m) return;
    fac.resize(n + 1);
    ifac.resize(n + 1);
    iv.resize(max(n + 1, 2));
    for (int i = m; i <= n; i++)
        fac[i] = fac[i - 1] * mint::raw(i);
    ifac[n] = fac[n].inv();
    for (int i = n; i >= m; i--) {
        ifac[i - 1] = ifac[i] * mint::raw(i);
        iv[i] = ifac[i] * fac[i - 1];
    }
}

inline mint C(int x, int y) {
    // choose x from y
    if (x < 0 || y < x) return 0;
    init(y);
    return fac[y] * ifac[x] * ifac[y - x];
}

inline mint binom(int y, int x) {
    return C(x, y);
}

////////////////////////////////////////////////////////////////
//
// template for MTT (three-prime CRT)
////////////////////////////////////////////////////////////////
const int FFT_MAX = 23;

template <unsigned MO>
struct MTTNTT {
    using num = ModInt<MO>;
    static constexpr unsigned MO2 = MO * 2;
    vector<num> FFT_RATIOS, INV_FFT_RATIOS;

    MTTNTT() : FFT_RATIOS(FFT_MAX, 1), INV_FFT_RATIOS(FFT_MAX, 1) {
        static_assert(MO < (1u << 30) && ((MO - 1) % (1 << FFT_MAX) == 0));
        vector<num> root(FFT_MAX + 1), iroot(FFT_MAX + 1);
        root[FFT_MAX] = num(3).pow((MO - 1) >> FFT_MAX);
        iroot[FFT_MAX] = root[FFT_MAX].inv();
        for (int i = FFT_MAX; i; i--)
            root[i - 1] = root[i] * root[i], iroot[i - 1] = iroot[i] * iroot[i];
        num x = 1, y = 1;
        for (int i = 0; i < FFT_MAX - 1; i++) {
            FFT_RATIOS[i] = root[i + 2] * x;
            INV_FFT_RATIOS[i] = iroot[i + 2] * y;
            x *= iroot[i + 2];
            y *= root[i + 2];
        }
    }

    // as[rev(i)] <- \sum_j \zeta^(ij) as[j]
    void fft(num* as, int n) const {
        assert(!(n & (n - 1)));
        assert(1 <= n);
        assert(n <= 1 << FFT_MAX);
        int m = n;
        if (m >>= 1) {
            for (int i = 0; i < m; ++i) {
                const unsigned x = as[i + m].x;
                as[i + m].x = as[i].x + MO - x;
                as[i].x += x;
            }
        }
        if (m >>= 1) {
            num prod = 1U;
            for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                for (int i = i0; i < i0 + m; ++i) {
                    const unsigned x = (prod * as[i + m]).x;
                    as[i + m].x = as[i].x + MO - x;
                    as[i].x += x;
                }
                prod *= FFT_RATIOS[__builtin_ctz(++h)];
            }
        }
        for (; m;) {
            if (m >>= 1) {
                num prod = 1U;
                for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                    for (int i = i0; i < i0 + m; ++i) {
                        const unsigned x = (prod * as[i + m]).x;
                        as[i + m].x = as[i].x + MO - x;
                        as[i].x += x;
                    }
                    prod *= FFT_RATIOS[__builtin_ctz(++h)];
                }
            }
            if (m >>= 1) {
                num prod = 1U;
                for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                    for (int i = i0; i < i0 + m; ++i) {
                        const unsigned x = (prod * as[i + m]).x;
                        as[i].x = (as[i].x >= MO2) ? (as[i].x - MO2) : as[i].x;
                        as[i + m].x = as[i].x + MO - x;
                        as[i].x += x;
                    }
                    prod *= FFT_RATIOS[__builtin_ctz(++h)];
                }
            }
        }
        for (int i = 0; i < n; ++i) {
            as[i].x = (as[i].x >= MO2) ? (as[i].x - MO2) : as[i].x;
            as[i].x = (as[i].x >= MO) ? (as[i].x - MO) : as[i].x;
        }
    }

    // as[i] <- (1/n) \sum_j \zeta^(-ij) as[rev(j)]
    void ifft(num* as, int n) const {
        assert(!(n & (n - 1)));
        assert(1 <= n);
        assert(n <= 1 << FFT_MAX);
        int m = 1;
        if (m < n >> 1) {
            num prod = 1U;
            for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                for (int i = i0; i < i0 + m; ++i) {
                    const unsigned long long y = as[i].x + MO - as[i + m].x;
                    as[i].x += as[i + m].x;
                    as[i + m].x = (prod.x * y) % MO;
                }
                prod *= INV_FFT_RATIOS[__builtin_ctz(++h)];
            }
            m <<= 1;
        }
        for (; m < n >> 1; m <<= 1) {
            num prod = 1U;
            for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                for (int i = i0; i < i0 + (m >> 1); ++i) {
                    const unsigned long long y = as[i].x + MO2 - as[i + m].x;
                    as[i].x += as[i + m].x;
                    as[i].x = (as[i].x >= MO2) ? (as[i].x - MO2) : as[i].x;
                    as[i + m].x = (prod.x * y) % MO;
                }
                for (int i = i0 + (m >> 1); i < i0 + m; ++i) {
                    const unsigned long long y = as[i].x + MO - as[i + m].x;
                    as[i].x += as[i + m].x;
                    as[i + m].x = (prod.x * y) % MO;
                }
                prod *= INV_FFT_RATIOS[__builtin_ctz(++h)];
            }
        }
        if (m < n) {
            for (int i = 0; i < m; ++i) {
                const unsigned y = as[i].x + MO2 - as[i + m].x;
                as[i].x += as[i + m].x;
                as[i + m].x = y;
            }
        }
        const num invN = num(n).inv();
        for (int i = 0; i < n; ++i) {
            as[i] *= invN;
        }
    }
};

template <unsigned MO>
vector<ModInt<MO>> convolution(const poly& f, const poly& g, int n) {
    static const MTTNTT<MO> ntt;
    vector<ModInt<MO>> a(n);
    for (size_t i = 0; i < f.size(); ++i)
        a[i] = f[i].x;
    ntt.fft(a.data(), n);
    if (&f == &g) {
        for (auto& x : a)
            x *= x;
    } else {
        vector<ModInt<MO>> b(n);
        for (size_t i = 0; i < g.size(); ++i)
            b[i] = g[i].x;
        ntt.fft(b.data(), n);
        for (int i = 0; i < n; ++i)
            a[i] *= b[i];
    }
    ntt.ifft(a.data(), n);
    a.resize(f.size() + g.size() - 1);
    return a;
}

// Composite moduli allowed; convolution length <=2^23.
poly mtt_exact(const poly& f, const poly& g) {
    if (f.empty() || g.empty()) return {};
    assert(f.size() + g.size() - 1 <= (1 << FFT_MAX));
    int m = f.size() + g.size() - 1;
    poly h(m);
    if (min(f.size(), g.size()) <= 32) {
        for (int i = 0; i < (int)f.size(); i++)
            for (int j = 0; j < (int)g.size(); j++)
                h[i + j] += f[i] * g[j];
        return h;
    }
    constexpr unsigned mod1 = 998244353, mod2 = 167772161, mod3 = 469762049;
    constexpr unsigned long long mod12 = 1ull * mod1 * mod2;
    static const unsigned inv1 = ModInt<mod2>(mod1).inv().x;
    static const unsigned inv2 = ModInt<mod3>(mod12).inv().x;
    assert((__int128)min(f.size(), g.size()) * (MOD - 1) * (MOD - 1) < (__int128)mod12 * mod3);
    int n = 1;
    while (n < m)
        n <<= 1;
    // 模数恰为变换质数，或系数上界足够小时，跳过多余的变换。
    auto convert = [&](const auto& values) {
        for (int i = 0; i < m; ++i)
            h[i] = values[i].x;
    };
    if (MOD == mod2) {
        convert(convolution<mod2>(f, g, n));
        return h;
    }
    if (MOD == mod3) {
        convert(convolution<mod3>(f, g, n));
        return h;
    }
    __uint128_t bound = (__uint128_t)min(f.size(), g.size()) * (MOD - 1) * (MOD - 1);
    auto a = convolution<mod1>(f, g, n);
    if (MOD == mod1 || bound < mod1) {
        convert(a);
        return h;
    }
    auto b = convolution<mod2>(f, g, n);
    auto low = [&](int i) {
        ull t = (b[i].x + mod2 - a[i].x % mod2) * 1ull * inv1 % mod2;
        return t * mod1 + a[i].x;
    };
    if (bound < mod12) {
        for (int i = 0; i < m; ++i)
            h[i] = low(i);
        return h;
    }
    auto c = convolution<mod3>(f, g, n);
    const ull scale = mod12 % MOD;
    for (int i = 0; i < m; ++i) {
        ull x = low(i), y = (c[i].x + mod3 - x % mod3) * inv2 % mod3;
        h[i] = x % MOD + scale * y % MOD;
    }
    return h;
}

// Quadratic lattice lift follows the supplied cp-algorithms FFT.
#pragma GCC push_options
#pragma GCC target("avx2,fma")
#pragma GCC optimize("O3", "no-unroll-loops")

struct MTTFFT {
    struct Point {
        vector<double> x, y;

        Point(int n) : x(n), y(n) {}
    };

    vector<double> w{1, 1}, v{0, 0};
    unsigned mod = 0, root = 0, d = 0;
    ll a = 0, b = 0, c = 0, e = 0;
    double scale = 1;

    static unsigned power(unsigned x, unsigned k, unsigned p) {
        unsigned y = 1;
        for (; k; k >>= 1, x = 1ull * x * x % p)
            if (k & 1) y = 1ull * y * x % p;
        return y;
    }

    static unsigned sqrt(unsigned x, unsigned p) {
        if (p % 4 == 3) return power(x, (p + 1) / 4, p);
        unsigned q = p - 1, z = 2;
        int s = __builtin_ctz(q);
        q >>= s;
        while (power(z, (p - 1) / 2, p) != p - 1)
            z++;
        unsigned c = power(z, q, p), t = power(x, q, p), r = power(x, (q + 1) / 2, p);
        while (t != 1) {
            int i = 0;
            unsigned v = t;
            while (v != 1)
                v = 1ull * v * v % p, i++;
            unsigned h = power(c, 1u << (s - i - 1), p);
            r = 1ull * r * h % p;
            c = 1ull * h * h % p;
            t = 1ull * t * c % p;
            s = i;
        }
        return r;
    }

    void setM(unsigned p) {
        if (mod == p) return;
        mod = p;
        d = 0;
        if (p < 3 || !(p & 1)) return;
        for (ll i = 3; i * i <= p; i += 2)
            if (p % i == 0) return;
        for (unsigned i = 1; i < min(p, 256u); i++)
            if (power(p - i, (p - 1) / 2, p) == 1) {
                d = i;
                break;
            }
        if (!d) return;
        root = sqrt(p - d, p);
        scale = std::sqrt(double(d));
        __int128 x = p, y = 0, z = -(ll)root, t = 1;
        auto norm = [&](__int128 x, __int128 y) {
            return x * x + d * y * y;
        };
        while (true) {
            if (norm(x, y) > norm(z, t)) swap(x, z), swap(y, t);
            __int128 v = x * z + d * y * t, l = norm(x, y);
            __int128 k = (2 * v + (v >= 0 ? l : -l)) / (2 * l);
            if (!k || norm(z - k * x, t - k * y) >= norm(z, t)) break;
            z -= k * x;
            t -= k * y;
        }
        a = x;
        b = y;
        c = z;
        e = t;
        assert(abs(a * e - b * c) == p);
    }

    void setN(int n) {
        for (int k = w.size(); k < n; k <<= 1) {
            w.resize(k * 2);
            v.resize(k * 2);
            long double step = acosl(-1) / k;
            for (int i = k / 2; i < k; i++) {
                w[i * 2] = w[i];
                v[i * 2] = v[i];
                long double x = step * (2 * i - k + 1);
                w[i * 2 + 1] = cosl(x);
                v[i * 2 + 1] = sinl(x);
            }
        }
    }

    // Fuse the last two forward / first two inverse levels in registers.
    template <bool inv>
    void leaf(double* px, double* py, int n) {
        for (int i = 0; i < n; i += 4) {
            auto x = _mm256_loadu_pd(px + i);
            auto y = _mm256_loadu_pd(py + i);
            if constexpr (inv) {
                auto u = _mm256_permute4x64_pd(x, 0xb1);
                auto v = _mm256_permute4x64_pd(y, 0xb1);
                x = _mm256_blend_pd(x + u, u - x, 0xa);
                y = _mm256_blend_pd(y + v, v - y, 0xa);
                u = x;
                x = _mm256_blend_pd(x, y, 8);
                y = _mm256_blend_pd(y, -u, 8);
                u = _mm256_permute4x64_pd(x, 0x4e);
                v = _mm256_permute4x64_pd(y, 0x4e);
                x = _mm256_blend_pd(x + u, u - x, 0xc);
                y = _mm256_blend_pd(y + v, v - y, 0xc);
            } else {
                auto u = _mm256_permute4x64_pd(x, 0x4e);
                auto v = _mm256_permute4x64_pd(y, 0x4e);
                x = _mm256_blend_pd(x + u, u - x, 0xc);
                y = _mm256_blend_pd(y + v, v - y, 0xc);
                u = x;
                x = _mm256_blend_pd(x, -y, 8);
                y = _mm256_blend_pd(y, u, 8);
                u = _mm256_permute4x64_pd(x, 0xb1);
                v = _mm256_permute4x64_pd(y, 0xb1);
                x = _mm256_blend_pd(x + u, u - x, 0xa);
                y = _mm256_blend_pd(y + v, v - y, 0xa);
            }
            _mm256_storeu_pd(px + i, x);
            _mm256_storeu_pd(py + i, y);
        }
    }

    // DIF forward / DIT inverse. Split real/imaginary arrays avoid shuffles.
    template <bool inv>
    void pass(double* px, double* py, int n, int k) {
        for (int l = 0; l < n; l += k * 2) {
            int j = 0;
            for (; j + 3 < k; j += 4) {
                int i = l + j;
                auto x = _mm256_loadu_pd(px + i);
                auto y = _mm256_loadu_pd(py + i);
                auto z = _mm256_loadu_pd(px + i + k);
                auto t = _mm256_loadu_pd(py + i + k);
                auto u = _mm256_loadu_pd(w.data() + k + j);
                auto v0 = _mm256_loadu_pd(v.data() + k + j);
                __m256d rx, ry, sx, sy;
                if (inv) {
                    auto p = _mm256_fmadd_pd(z, u, _mm256_mul_pd(t, v0));
                    auto q = _mm256_fmsub_pd(t, u, _mm256_mul_pd(z, v0));
                    rx = x + p;
                    ry = y + q;
                    sx = x - p;
                    sy = y - q;
                } else {
                    rx = x + z;
                    ry = y + t;
                    x -= z;
                    y -= t;
                    sx = _mm256_fmsub_pd(x, u, _mm256_mul_pd(y, v0));
                    sy = _mm256_fmadd_pd(y, u, _mm256_mul_pd(x, v0));
                }
                _mm256_storeu_pd(px + i, rx);
                _mm256_storeu_pd(py + i, ry);
                _mm256_storeu_pd(px + i + k, sx);
                _mm256_storeu_pd(py + i + k, sy);
            }
        }
    }

    template <bool inv>
    void fft(Point& a) {
        int n = a.x.size();
        setN(n);
        double *x = a.x.data(), *y = a.y.data();
        int block = min(n, 8192);
        if constexpr (!inv)
            for (int k = n / 2; k >= block; k >>= 1)
                pass<false>(x, y, n, k);
        for (int i = 0; i < n; i += block) {
            if constexpr (inv) leaf<true>(x + i, y + i, block);
            for (int k = inv ? 4 : block / 2; inv ? k < block : k >= 4; inv ? k <<= 1 : k >>= 1)
                pass<inv>(x + i, y + i, block, k);
            if constexpr (!inv) leaf<false>(x + i, y + i, block);
        }
        if constexpr (inv)
            for (int k = block; k < n; k <<= 1)
                pass<true>(x, y, n, k);
    }

    static __m256d round(__m256d x) {
        return _mm256_round_pd(x, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    }

    // Independent stochastic rounding keeps the lift approximately centered.
    void read(Point& f, const poly& g, ull seed) {
        double det = double(a) * e - double(b) * c;
        auto qa = _mm256_set1_pd(e / det), qb = _mm256_set1_pd(-b / det);
        auto va = _mm256_set1_pd(a), vb = _mm256_set1_pd(b);
        auto vc = _mm256_set1_pd(c), ve = _mm256_set1_pd(e);
        auto vs = _mm256_set1_pd(scale), iv = _mm256_set1_pd(0x1p-32);
        __m256i state = _mm256_set_epi64x(seed + 3, seed + 2, seed + 1, seed);
        int n = g.size(), i = 0;
        for (; i + 3 < n; i += 4) {
            state ^= _mm256_slli_epi64(state, 13);
            state ^= _mm256_srli_epi64(state, 7);
            state ^= _mm256_slli_epi64(state, 17);
            auto lo = _mm256_castsi256_si128(state);
            auto hi = _mm256_extracti128_si256(state, 1);
            auto noise = _mm256_cvtepi32_pd(_mm_unpacklo_epi64(lo, hi)) * iv;
            auto x = _mm256_cvtepi32_pd(_mm_loadu_si128((const __m128i*)(g.data() + i)));
            auto q = round(x * qa + noise), t = round(x * qb + noise);
            auto re = _mm256_fnmadd_pd(t, vc, _mm256_fnmadd_pd(q, va, x));
            auto im = _mm256_fnmadd_pd(t, ve, -q * vb) * vs;
            _mm256_storeu_pd(f.x.data() + i, re);
            _mm256_storeu_pd(f.y.data() + i, im);
        }
        for (; i < n; i++) {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            double x = g[i].x, noise = int(seed) * 0x1p-32;
            double q = nearbyint(x * e / det + noise), t = nearbyint(-x * b / det + noise);
            f.x[i] = x - q * a - t * c;
            f.y[i] = (-q * b - t * e) * scale;
        }
    }

    bool usable(int n, int m) {
        setM(MOD);
        // Conservative empirical budget, not an exact-arithmetic guarantee.
        return d && (__uint128_t)(n + m - 1) * d * MOD * MOD <= ((__uint128_t)1 << 84);
    }

    poly mul(const poly& f, const poly& g) {
        int m = f.size() + g.size() - 1, n = 1;
        while (n < m)
            n <<= 1;
        Point a(n), b(n);
        read(a, f, 0x123456789abcdefull);
        read(b, g, 0xfedcba987654321ull);
        fft<false>(a);
        fft<false>(b);
        for (int i = 0; i < n; i += 4) {
            auto x = _mm256_loadu_pd(a.x.data() + i);
            auto y = _mm256_loadu_pd(a.y.data() + i);
            auto z = _mm256_loadu_pd(b.x.data() + i);
            auto t = _mm256_loadu_pd(b.y.data() + i);
            _mm256_storeu_pd(a.x.data() + i, _mm256_fmsub_pd(x, z, y * t));
            _mm256_storeu_pd(a.y.data() + i, _mm256_fmadd_pd(x, t, y * z));
        }
        fft<true>(a);
        poly h(m);
        for (int i = 0; i < m; i++) {
            ll x = llround(a.x[i] / n) % MOD, y = llround(a.y[i] / (n * scale)) % MOD;
            h[i] = x + y * root;
        }
        return h;
    }
};

#pragma GCC pop_options
MTTFFT mtt;

// Odd primes use the lattice FFT; other moduli / large sizes use exact CRT.
poly operator*(const poly& f, const poly& g) {
    if (f.empty() || g.empty()) return {};
    assert(f.size() + g.size() - 1 <= (1 << FFT_MAX));
    if (min(f.size(), g.size()) <= 32 || MOD == 998244353 || MOD == 167772161 || MOD == 469762049 ||
        !mtt.usable(f.size(), g.size()))
        return mtt_exact(f, g);
    return mtt.mul(f, g);
}

// Transposed multiplication: (f/g)[i] = sum_j f[i+j]*g[j].
// Correlation: h[i]=sum f[i+j]*g[j]; not polynomial division.
poly operator/(const poly& f, poly g) {
    if (f.empty() || g.empty()) return poly(f.size());
    int m = g.size();
    reverse(g.begin(), g.end());
    g = f * g;
    return poly(g.begin() + m - 1, g.end());
}

void operator+=(poly& f, const poly& g) {
    if (f.size() < g.size()) f.resize(g.size());
    for (int i = 0; i < (int)g.size(); i++)
        f[i] += g[i];
}

poly operator+(poly f, const poly& g) {
    f += g;
    return f;
}

void operator-=(poly& f, const poly& g) {
    if (f.size() < g.size()) f.resize(g.size());
    for (int i = 0; i < (int)g.size(); i++)
        f[i] -= g[i];
}

poly operator-(poly f, const poly& g) {
    f -= g;
    return f;
}

poly operator*(poly f, mint x) {
    for (auto& y : f)
        y *= x;
    return f;
}

poly operator*(mint x, poly f) {
    for (auto& y : f)
        y *= x;
    return f;
}

// 一趟 Horner 同时求 f(x) 和导数 f'(x)，O(n)。
pair<mint, mint> eval_deriv(const poly& f, mint x) {
    mint y = 0, dy = 0;
    for (auto it = f.rbegin(); it != f.rend(); ++it) {
        dy = dy * x + y;
        y = y * x + *it;
    }
    return {y, dy};
}

mint eval(const poly& f, mint x) {
    return f(x);
}

// Formal inverse; constant term must be invertible.
// FPS length <=2^22; divisions require units modulo MOD.
poly inv(const poly& f) {
    assert(!f.empty() && f[0] && f.size() <= (1 << (FFT_MAX - 1)));
    int n = f.size();
    poly g{f[0].inv()};
    while ((int)g.size() < n) {
        int m = min(n, (int)g.size() * 2);
        poly h = poly(f.begin(), f.begin() + m) * g;
        h.resize(m);
        for (auto& x : h)
            x = -x;
        h[0] += 2;
        g = g * h;
        g.resize(m);
    }
    return g;
}

poly diff(poly f) {
    if (f.empty()) return {};
    for (int i = 1; i < (int)f.size(); i++)
        f[i - 1] = f[i] * i;
    f.pop_back();
    return f;
}

poly integ(poly f) {
    int n = f.size();
    init(n);
    f.resize(n + 1);
    for (int i = n; i; i--)
        f[i] = f[i - 1] * iv[i];
    f[0] = 0;
    return f;
}

// Formal logarithm; f[0]=1. Integration denominators must be invertible.
poly ln(const poly& f) {
    assert(!f.empty() && f[0].x == 1 && f.size() < (size_t)MOD && f.size() <= (1 << (FFT_MAX - 1)));
    poly g = diff(f) * inv(f);
    g.resize(f.size() - 1);
    return integ(move(g));
}

// Formal exponential; f[0]=0. Integration denominators must be invertible.
poly exp(const poly& f) {
    assert(!f.empty() && !f[0] && f.size() < (size_t)MOD && f.size() <= (1 << (FFT_MAX - 1)));
    int n = f.size();
    poly g{1};
    while ((int)g.size() < n) {
        int m = min(n, (int)g.size() * 2);
        poly h = g;
        h.resize(m);
        h = ln(h);
        for (int i = 0; i < m; i++)
            h[i] = f[i] - h[i];
        h[0] += 1;
        g = g * h;
        g.resize(m);
    }
    return g;
}

struct PolyGCD {
    struct Mat {
        poly a{1}, b, c, d{1};
    };

    static void trim(poly& a) {
        while (!a.empty() && !a.back())
            a.pop_back();
    }

    static poly high(const poly& a, int k) { return poly(a.begin() + min(k, (int)a.size()), a.end()); }

    static void apply(const Mat& m, poly& a, poly& b) {
        poly x = m.a * a + m.b * b, y = m.c * a + m.d * b;
        trim(x);
        trim(y);
        a = move(x);
        b = move(y);
    }

    static Mat mul(const Mat& x, const Mat& y) {
        Mat z{x.a * y.a + x.b * y.c, x.a * y.b + x.b * y.d, x.c * y.a + x.d * y.c, x.c * y.b + x.d * y.d};
        trim(z.a);
        trim(z.b);
        trim(z.c);
        trim(z.d);
        return z;
    }

    static poly div(poly& a, const poly& b) {
        int n = a.size(), m = b.size(), k = n - m + 1;
        poly q(k);
        if (min(m, k) <= 32) {
            mint v = b.back().inv();
            for (int i = k - 1; i >= 0; i--) {
                q[i] = a[i + m - 1] * v;
                for (int j = 0; j < m; j++)
                    a[i + j] -= q[i] * b[j];
            }
        } else {
            poly x(a.rbegin(), a.rbegin() + k), y(b.rbegin(), b.rend());
            y.resize(k);
            q = x * inv(move(y));
            q.resize(k);
            reverse(q.begin(), q.end());
            a -= q * b;
        }
        a.resize(m - 1);
        trim(a);
        return q;
    }

    static void step(Mat& m, poly& a, poly& b) {
        poly q = div(a, b);
        swap(a, b);
        poly x = m.a - q * m.c, y = m.b - q * m.d;
        trim(x);
        trim(y);
        m.a = move(m.c);
        m.b = move(m.d);
        m.c = move(x);
        m.d = move(y);
    }

    static Mat solve(poly a, poly b) {
        int k = (a.size() + 1) / 2;
        Mat m;
        if ((int)b.size() <= k) return m;
        if (a.size() <= 64) {
            while ((int)b.size() > k)
                step(m, a, b);
            return m;
        }
        m = solve(high(a, k), high(b, k));
        apply(m, a, b);
        if ((int)b.size() <= k) return m;
        step(m, a, b);
        if ((int)b.size() <= k) return m;
        int j = 2 * k - (int)a.size() + 1;
        return mul(solve(high(a, j), high(b, j)), m);
    }
};

// Shortest order d=c.size()-1: c[0]=1, sum c[j]*a[i-j]=0 for i>=d.
// Half-GCD: O(n log^2 n). Use a prime modulus; keep trailing zeroes.
poly bm(const poly& a) {
    if (a.size() <= 64) {
        poly c{1}, b{1};
        int len = 0, shift = 1;
        mint inv_d = 1;
        for (int i = 0; i < (int)a.size(); i++) {
            mint d = a[i];
            for (int j = 1; j <= len; j++)
                d += c[j] * a[i - j];
            if (!d) {
                shift++;
                continue;
            }
            bool grow = 2 * len <= i;
            poly old;
            if (grow) old = c;
            mint v = d * inv_d;
            if (c.size() < b.size() + shift) c.resize(b.size() + shift);
            for (int j = 0; j < (int)b.size(); j++)
                c[j + shift] -= v * b[j];
            if (grow) {
                len = i + 1 - len;
                b = move(old);
                inv_d = d.inv();
                shift = 1;
            } else
                shift++;
        }
        c.resize(len + 1);
        return c;
    }
    poly x(a.size() + 1), y(a.rbegin(), a.rend());
    x.back() = 1;
    PolyGCD::trim(y);
    if (y.empty()) return {1};
    auto m = PolyGCD::solve(x, y);
    PolyGCD::apply(m, x, y);
    while (y.size() >= m.d.size())
        PolyGCD::step(m, x, y);
    poly c = move(m.d);
    assert(!c.empty() && c.back());
    mint v = c.back().inv();
    reverse(c.begin(), c.end());
    for (mint& i : c)
        i *= v;
    return c;
}

// Return [x^k] f/g; g[0] must be invertible, k>=0.
mint coef(poly numerator, poly denominator, ll k) {
    assert(k >= 0 && !denominator.empty() && denominator[0]);
    auto take_parity = [](poly& f, int parity) {
        size_t out = 0;
        for (size_t i = parity; i < f.size(); i += 2)
            f[out++] = f[i];
        f.resize(out);
    };
    // Bostan–Mori：Q(x)Q(-x) 只含偶次项。分子取与 k 同奇偶的项后，下标减半。
    while (k && !numerator.empty()) {
        if (k < (ll)numerator.size()) numerator.resize(k + 1);
        if (k < (ll)denominator.size()) denominator.resize(k + 1);
        poly reflected = denominator;
        for (size_t i = 1; i < reflected.size(); i += 2)
            reflected[i] = -reflected[i];
        numerator = move(numerator) * reflected;
        denominator = move(denominator) * move(reflected);
        take_parity(numerator, k & 1);
        take_parity(denominator, 0);
        k >>= 1;
    }
    return numerator.empty() ? mint(0) : numerator[0] / denominator[0];
}

// Infer a recurrence, then return its 0-based k-th term.
// Supply at least 2*d terms for a sequence of order d.
mint kth(poly f, ll k) {
    assert(k >= 0);
    if (k < (ll)f.size()) return f[k];
    poly g = bm(f);
    f.resize(g.size() - 1);
    poly s = f * g;
    s.resize(g.size() - 1);
    return coef(move(s), move(g), k);
}

// [x^0..x^(n-1)] f^k，非负整数幂。适用于合数模，约定 f^0=1。
// 时间 O(M(n) log(k+1))，每次实际卷积长度须在当前模板范围内。
// 例：pow_trunc(poly{0,1,1},2,4) 得到 {0,0,1,2}。
poly pow_trunc(const poly& f, ull k, int n) {
    assert(n >= 0);
    if (!n) return {};
    poly ans{1};
    if (!k) {
        ans.resize(n);
        return ans;
    }
    int end = min<size_t>(n, f.size()), lo = 0;
    while (lo < end && !f[lo])
        ++lo;
    if (lo == end || (lo && k > (ull)(n - 1) / lo)) return poly(n);
    // 写成 f=x^lo*g，提前扣除 k*lo 次幂；上面的除法判断保证乘积不会溢出。
    int skip = lo * k, keep = n - skip;
    end = min(end, lo + keep);
    while (end > lo && !f[end - 1])
        --end;
    poly base(f.begin() + lo, f.begin() + end);
    for (; k; k >>= 1) {
        if (k & 1) {
            ans = ans * base;
            if ((int)ans.size() > keep) ans.resize(keep);
        }
        if (k > 1) {
            base = base * base;
            if ((int)base.size() > keep) base.resize(keep);
        }
    }
    ans.insert(ans.begin(), skip, 0);
    ans.resize(n);
    return ans;
}

// Product of all factors; an empty list returns {1}.
// Merge shortest first; pass move(a) to avoid copying the input.
poly prod(vector<poly> factors) {
    using T = poly::value_type;
    using Entry = pair<size_t, int>;
    assert(factors.size() <= INT_MAX);
    priority_queue<Entry, vector<Entry>, greater<Entry>> shortest;
    T scale = 1;
    size_t length = 1;
    for (int i = 0; i < (int)factors.size(); ++i) {
        const auto& f = factors[i];
        if (f.empty()) return {};
        assert(f.size() - 1 <= poly().max_size() - length);
        length += f.size() - 1;
        if (f.size() == 1)
            scale *= f[0];
        else
            shortest.emplace(f.size(), i);
    }
    // 常数因子只在最后统一乘一次。即使乘积为零也保留完整的输出长度。
    if (!scale) return poly(length);
    if (shortest.empty()) return {scale};
    auto pop_index = [&] {
        int id = shortest.top().second;
        shortest.pop();
        return id;
    };
    while (shortest.size() > 1) {
        int left = pop_index(), right = pop_index();
        factors[left] = move(factors[left]) * move(factors[right]);
        poly().swap(factors[right]);
        shortest.emplace(factors[left].size(), left);
    }
    poly& result = factors[shortest.top().second];
    if (scale != T(1))
        for (T& x : result)
            x *= scale;
    return move(result);
}

// Product tree shared by evaluation and interpolation; coefficients low first.
struct PolyTree {
private:
    int n = 0;
    poly x, ig;
    vector<poly> g;

    void build(int u, int l, int r) {
        if (l == r) {
            g[u] = {-x[l], 1};
            return;
        }
        int m = (l + r) >> 1, v = u + 2 * (m - l + 1);
        build(u + 1, l, m);
        build(v, m + 1, r);
        g[u] = g[u + 1] * g[v];
    }

    // First k coefficients of the correlation with reverse(b).
    static poly down(const poly& a, const poly& b, int k) {
        k = min(k, (int)a.size());
        int m = b.size() - 1;
        if (k <= 32) {
            poly c(k);
            for (int i = 0; i < k; i++)
                for (int j = 0; j <= m && i + j < (int)a.size(); j++)
                    c[i] += a[i + j] * b[m - j];
            return c;
        }
        poly c = a * b;
        return poly(c.begin() + m, c.begin() + m + k);
    }

    // Keep the original transform limit when the root correlation is too large.
    static poly rem(poly a, const poly& b) {
        if (a.size() < b.size()) return a;
        int k = a.size() - b.size() + 1;
        poly q(a.rbegin(), a.rbegin() + k), v(b.rbegin(), b.rend());
        v.resize(k);
        q = q * inv(v);
        q.resize(k);
        reverse(q.begin(), q.end());
        q = q * b;
        a.resize(b.size() - 1);
        for (int i = 0; i < (int)a.size(); i++)
            a[i] -= q[i];
        return a;
    }

    void eval_rem(poly a, int u, int l, int r, poly& ans) const {
        if (r - l < 32) {
            for (int i = l; i <= r; i++)
                ans[i] = ::eval(a, x[i]);
            return;
        }
        int m = (l + r) >> 1, v = u + 2 * (m - l + 1);
        eval_rem(rem(a, g[u + 1]), u + 1, l, m, ans);
        eval_rem(rem(move(a), g[v]), v, m + 1, r, ans);
    }

    void eval(poly a, int u, int l, int r, poly& ans) const {
        if (a.empty()) return;
        if (l == r) {
            ans[l] = a[0];
            return;
        }
        int m = (l + r) >> 1, v = u + 2 * (m - l + 1);
        eval(down(a, g[v], m - l + 1), u + 1, l, m, ans);
        eval(down(a, g[u + 1], r - m), v, m + 1, r, ans);
    }

    poly join(const poly& a, int u, int l, int r) const {
        if (l == r) return {a[l]};
        int m = (l + r) >> 1, v = u + 2 * (m - l + 1);
        return join(a, u + 1, l, m) * g[v] + join(a, v, m + 1, r) * g[u + 1];
    }

public:
    PolyTree() = default;

    explicit PolyTree(poly a) { set(move(a)); }

    // Replace the evaluation points; empty input clears the tree and cache.
    void set(poly a = {}) {
        assert(a.size() < (1u << 23));
        x = move(a);
        n = x.size();
        ig.clear();
        g.clear();
        if (n) {
            g.resize(2 * n - 1);
            build(0, 0, n - 1);
        }
    }

    // f(x[i]); repeated points allowed. O(M(m)+M(n)log(n)), m=f.size().
    // One root inverse, then transposed products; cache reused for fixed points.
    poly eval(const poly& f) {
        poly ans(n);
        if (!n || f.empty()) return ans;
        if (n <= 32 || f.size() <= 32) {
            for (int i = 0; i < n; i++)
                ans[i] = ::eval(f, x[i]);
            return ans;
        }
        int m = f.size();
        if (m > (1 << 22)) {
            eval_rem(f, 0, 0, n - 1, ans);
            return ans;
        }
        if ((int)ig.size() < m) {
            poly a(g[0].rbegin(), g[0].rend());
            a.resize(m);
            ig = inv(a);
        }
        poly a(ig.begin(), ig.begin() + m);
        reverse(a.begin(), a.end());
        eval(down(f, a, n), 0, 0, n - 1, ans);
        return ans;
    }

    // n coefficients interpolating (x[i],y[i]); pairwise differences must be units.
    // O(n log^2 n) time, O(n log n) space; empty input returns empty.
    poly interp(const poly& y) {
        assert(y.size() == x.size());
        if (!n) return {};
        poly d = eval(diff(g[0])), pre(n + 1, 1);
        for (int i = 0; i < n; i++) {
            assert(d[i]);
            pre[i + 1] = pre[i] * d[i];
        }
        mint v = pre[n].inv();
        for (int i = n - 1; i >= 0; i--) {
            mint t = v * pre[i];
            v *= d[i];
            d[i] = y[i] * t;
        }
        return join(d, 0, 0, n - 1);
    }
};

// One-shot evaluation; use PolyTree for repeated queries at the same points.
poly eval(poly f, poly x) {
    if (x.size() <= 32 || f.size() <= 32) {
        poly ans(x.size());
        for (int i = 0; i < (int)x.size(); i++)
            ans[i] = eval(f, x[i]);
        return ans;
    }
    return PolyTree(move(x)).eval(f);
}

struct PolyComp {
    static void solve(poly& x, const poly& f, int m, int n, mint w) {
        int o = m * n;
        if (n == 1) {
            if (!w) {
                x = f;
                x.resize(o);
                return;
            }
            init(2 * m - 1);
            x.resize(m + 1);
            mint v = ifac[m - 1];
            for (int i = 0; i <= m; i++) {
                x[m - i] = v * fac[m - 1 + i] * ifac[i];
                v *= w;
            }
            x = x * f;
            x.erase(x.begin(), x.begin() + m);
            x.resize(o);
            return;
        }
        poly y(2 * o), z(2 * o), u(2 * o);
        for (int i = 0; i < m; i++)
            copy_n(x.begin() + i * n, n, y.begin() + 2 * i * n);
        poly v = y;
        for (int i = 1; i < 2 * o; i += 2)
            v[i] = -v[i];
        poly h = y * v;
        h.resize(4 * o);
        for (int i = 0; i < 2 * o; i++)
            h[2 * o + i] += y[i] + v[i];
        for (int i = 0; i < 2 * o; i++)
            z[i] = h[2 * i];
        poly().swap(h);
        for (int i = 1; i < 2 * m; i++)
            copy_n(z.begin() + i * n, n / 2, z.begin() + i * (n / 2));
        z.resize(o);
        solve(z, f, 2 * m, n / 2, w);
        for (int i = 0; i < 2 * m; i++)
            copy_n(z.begin() + i * (n / 2), n / 2, u.begin() + i * n);
        x.assign(4 * o, 0);
        for (int i = 0; i < 2 * o; i++)
            x[2 * i] = u[i];
        x = x * v;
        x.resize(4 * o);
        for (int i = 0; i < o; i++)
            x[2 * o + 2 * i] += u[i];
        for (int i = 0; i < m; i++)
            copy_n(x.begin() + 2 * (i + m) * n, n, x.begin() + i * n);
        x.resize(o);
    }
};

// f(g(x)) mod x^n; n defaults to f.size(). g[0] may be nonzero.
// O(k log^2 k), k=max(n,f.size())<=2^20.
// Nonzero g[0] also requires (2*ceil_pow2(k)-1)! invertible.
poly compose(poly f, const poly& g, int n = -1) {
    if (n < 0) n = f.size();
    assert(0 <= n && n <= (1 << 20));
    if (!n) return {};
    mint w = g.empty() ? mint(0) : g[0];
    if (!w && f.size() > (size_t)n) f.resize(n);
    assert(f.size() <= (1 << 20));
    if (f.empty()) return poly(n);
    if (n <= 32) {
        poly x(n), y(n);
        for (int i = (int)f.size() - 1; i >= 0; i--) {
            fill(y.begin(), y.end(), 0);
            for (int j = 0; j < n; j++)
                for (int k = 0; k < min(n - j, (int)g.size()); k++)
                    y[j + k] += x[j] * g[k];
            y[0] += f[i];
            swap(x, y);
        }
        return x;
    }
    int k = 1;
    while (k < max(n, (int)f.size()))
        k <<= 1;
    poly x(k);
    for (int i = 0; i < min(n, (int)g.size()); i++)
        x[i] = -g[i];
    PolyComp::solve(x, f, 1, k, w);
    x.resize(n);
    return x;
}

// g(0)=0, f(g(x))=x mod x^n; f[0]=0, f[1] and 1..n-1 invertible.
// O(n log^2 n) time, O(n) space; n defaults to f.size().
poly revert(poly f, int n = -1) {
    if (n < 0) n = f.size();
    assert(0 <= n && n <= (1 << 20));
    if (!n) return {};
    assert(f.empty() || !f[0]);
    if (n == 1) return {0};
    assert(f.size() > 1 && f[1]);
    if (n == 2) return {0, f[1].inv()};
    f.resize(n);
    int len = 1;
    while (len < n)
        len <<= 1;
    poly x(2 * len), y(2 * len), u, v;
    mint w = f[1].inv(), p = -1;
    for (int i = 1; i < n; i++) {
        p *= w;
        x[i] = f[i] * p;
    }
    y[0] = 1;
    int j = 1;
    for (int i = n; i > 1; j <<= 1) {
        int o = (i + 1) / 2, m = 2 * i * j;
        u.assign(m, 0);
        v.assign(m, 0);
        for (int k = 0; k < j; k++) {
            copy_n(x.begin() + i * k, i, u.begin() + 2 * i * k);
            copy_n(y.begin() + i * k, i, v.begin() + 2 * i * k);
        }
        poly a = u;
        for (int k = 1; k < m; k += 2)
            a[k] = -a[k];
        poly b = u * a, c = v * a;
        b.resize(2 * m);
        c.resize(2 * m);
        for (int k = 0; k < m; k++)
            b[m + k] += u[k] + a[k], c[m + k] += v[k];
        x.resize(m);
        y.resize(m);
        for (int k = 0; k < m; k++)
            x[k] = b[2 * k], y[k] = c[2 * k + ((i - 1) & 1)];
        for (int k = 1; k < 2 * j; k++) {
            copy_n(x.begin() + i * k, o, x.begin() + o * k);
            copy_n(y.begin() + i * k, o, y.begin() + o * k);
        }
        i = o;
    }
    y.resize(j);
    reverse(y.begin(), y.end());
    y.resize(n);
    init(n - 1);
    for (int i = 1; i < n; i++)
        y[i] *= (n - 1) * iv[i];
    reverse(y.begin(), y.end());
    y.resize(n - 1);
    y = exp(ln(move(y)) * (-iv[n - 1])) * w;
    y.insert(y.begin(), 0);
    return y;
}

// Interpolate arbitrary points; return n coefficients, degree < n.
// O(n log^2 n) time, O(n log n) space. Pairwise x differences must be units.
poly interp(const vector<mint>& x, const vector<mint>& y) {
    return PolyTree(x).interp(y);
}

// Return f(exp(x)) mod x^n, n=f.size(); require 1,...,n-1 invertible.
// Also: i![x^i]f(exp(x))=sum_j f[j]*j^i. O(n log^2 n).
poly compose_exp(poly f) {
    int n = f.size();
    if (!n) return {};
    init(n - 1);
    function<pair<poly, poly>(int, int)> solve = [&](int l, int r) {
        if (l == r) return make_pair(poly{f[l]}, poly{1, -mint(l)});
        int m = (l + r) / 2;
        auto a = solve(l, m), b = solve(m + 1, r);
        return make_pair(a.first * b.second + b.first * a.second, a.second * b.second);
    };
    auto a = solve(0, n - 1);
    poly g = a.first * inv(a.second);
    g.resize(n);
    for (int i = 0; i < n; i++)
        g[i] *= ifac[i];
    return g;
}

// All transforms keep n=a.size(); require 1,...,n-1 invertible.
// b[i]=sum_{j<=i} C(i,j)*c^(i-j)*a[j]. O(n log n).
// upper=true: b[i]=sum_{j>=i} C(j,i)*c^(j-i)*a[j]=[x^i]a(x+c).
// c=1 is the forward transform; c=-1 undoes it (in general use -c).
// Lower: sum weights over subsets. Upper: choose i marked properties;
// use c=-1 to recover counts satisfying exactly i properties.
poly binom_transform(poly a, mint c = 1, bool upper = false) {
    int n = a.size();
    if (!n) return {};
    init(n - 1);
    poly b(n);
    mint p = 1;
    for (int i = 0; i < n; i++) {
        a[i] *= upper ? fac[i] : ifac[i];
        b[i] = p * ifac[i];
        p *= c;
    }
    if (upper) reverse(a.begin(), a.end());
    a = a * b;
    a.resize(n);
    if (upper) reverse(a.begin(), a.end());
    for (int i = 0; i < n; i++)
        a[i] *= upper ? ifac[i] : fac[i];
    return a;
}

// b[i]=sum_{j<=i} (-1)^j*C(i,j)*a[j]; applying twice returns a.
// upper=true uses j>=i and C(j,i), still with the sign (-1)^j.
poly binom_involution(poly a, bool upper = false) {
    for (int i = 1; i < (int)a.size(); i += 2)
        a[i] = -a[i];
    return binom_transform(move(a), 1, upper);
}

// c(i,j): unsigned first kind; S(i,j): second kind.
// kind=1: b[i]=sum c(i,j)*a[j]; inverse uses (-1)^(i-j)*S(i,j).
// kind=2: b[i]=sum S(i,j)*a[j]; inverse uses (-1)^(i-j)*c(i,j).
// Normally 0<=j<=i. upper=true transposes the matrix: i<=j<n.
// Lower kind=1: power sums -> rising-factorial sums; inverse undoes it.
// Lower kind=2: partition into j blocks weighted by a[j].
// Lower inverse kind=2: power sums -> falling-factorial sums.
// Upper kind=2: power coefficients -> falling-factorial coefficients.
// Upper kind=1: rising-factorial coefficients -> power coefficients.
// Values are not divided by factorials. O(n log^2 n).
poly stirling_transform(poly a, int kind = 2, bool inverse = false, bool upper = false) {
    assert(kind == 1 || kind == 2);
    int n = a.size();
    if (!n) return {};
    init(n - 1);
    bool first = (kind == 1) != inverse;
    if (upper) {
        if (first) {
            function<pair<poly, poly>(int, int)> solve = [&](int l, int r) {
                if (l == r) return make_pair(poly{inverse ? -mint(l) : mint(l), 1}, poly{a[l]});
                int m = (l + r) / 2;
                auto x = solve(l, m), y = solve(m + 1, r);
                return make_pair(x.first * y.first, x.second + x.first * y.second);
            };
            a = solve(0, n - 1).second;
            a.resize(n);
            return a;
        }
        poly x(n);
        for (int i = 0; i < n; i++)
            x[i] = inverse ? -mint(i) : mint(i);
        a = binom_transform(eval(move(a), move(x)), -1);
        for (int i = 0; i < n; i++) {
            a[i] *= ifac[i];
            if (inverse && (i & 1)) a[i] = -a[i];
        }
        return a;
    }
    poly g(n);
    for (int i = 0; i < n; i++)
        a[i] *= ifac[i];
    for (int i = 1; i < n; i++) {
        g[i] = first ? iv[i] : ifac[i];
        if (inverse && !(i & 1)) g[i] = -g[i];
    }
    a = compose(move(a), g, n);
    for (int i = 0; i < n; i++)
        a[i] *= fac[i];
    return a;
}

// Row {c(n,0),...,c(n,n)}, coefficients of x*(x+1)*...*(x+n-1).
// sign=true returns s(n,k)=(-1)^(n-k)*c(n,k), the falling product.
// O(n log n); requires 1,...,n invertible. n=0 returns {1}.
poly stirling1(int n, bool sign = false) {
    assert(n >= 0);
    if (!n) return {1};
    init(n);
    poly a{1};
    for (int k = 31 - __builtin_clz((unsigned)n); k >= 0; k--) {
        int m = a.size() - 1;
        a = a * binom_transform(a, mint(m), true);
        if (n >> k & 1) {
            a.push_back(0);
            for (int i = (int)a.size() - 1; i > 0; i--)
                a[i] = a[i - 1] + a[i] * mint(2 * m);
            a[0] *= mint(2 * m);
        }
    }
    if (sign)
        for (int i = 0; i <= n; i++)
            if ((n - i) & 1) a[i] = -a[i];
    return a;
}

// Row {S(n,0),...,S(n,n)}: partitions of n labels into k nonempty blocks.
// O(n log n); requires 1,...,n invertible. n=0 returns {1}.
poly stirling2(int n) {
    assert(n >= 0);
    init(n);
    poly a(n + 1), b(n + 1);
    for (int i = 0; i <= n; i++) {
        a[i] = mint(i).pow(n) * ifac[i];
        b[i] = (i & 1) ? -ifac[i] : ifac[i];
    }
    a = a * b;
    a.resize(n + 1);
    return a;
}

// Column {c(i,k):0<=i<=n} (kind=1) or {S(i,k):0<=i<=n} (kind=2).
// sign=true is only for kind=1: (-1)^(i-k)*c(i,k).
// O(n log n); requires 1,...,n invertible. k>n gives all zeroes.
poly stirling_col(int n, int k, int kind = 2, bool sign = false) {
    assert(n >= 0 && k >= 0 && (kind == 1 || kind == 2) && (!sign || kind == 1));
    poly a(n + 1);
    if (k > n) return a;
    if (!k) {
        a[0] = 1;
        return a;
    }
    init(n);
    int m = n - k + 1;
    poly g(m);
    for (int i = 0; i < m; i++)
        g[i] = kind == 1 ? iv[i + 1] : ifac[i + 1];
    g = exp(ln(g) * mint(k));
    for (int i = 0; i < m; i++) {
        a[i + k] = g[i] * fac[i + k] * ifac[k];
        if (sign && (i & 1)) a[i + k] = -a[i + k];
    }
    return a;
}

// end for polynomial/mtt-fast-full.cpp
/////////////////////////
// !!!!! Call mint::setM(mod) first; requires AVX2/FMA and <immintrin.h>.
// FFT has rounding risk; use mtt_exact(f,g) for exact convolution. !!!!
// !!!!! Transforms need invertible factorials. !!!!
