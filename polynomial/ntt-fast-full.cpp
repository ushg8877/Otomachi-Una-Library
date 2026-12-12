////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/ntt-fast-full.cpp
//
////////////////////////////////////////////////////////////////
template <unsigned _M>
struct ModInt {
    static constexpr unsigned MOD = _M;
    static_assert(1 < MOD && MOD <= INT_MAX);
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
        x = static_cast<unsigned long long>(x) * a.x % MOD;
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

//////////////////////////////////////////////////////////////////

const int MOD = 998244353;
using mint = ModInt<MOD>;
vector<mint> fac{1}, ifac{1}, iv{0, 1};

void init(int n = 0) {
    assert(0 <= n && n < MOD);
    int m = fac.size();
    if (n < m) return;
    n = max(n, (int)min(2ll * m, (ll)MOD - 1));
    fac.resize(n + 1);
    ifac.resize(n + 1);
    iv.resize(max(n + 1, 2));
    for (int i = m; i <= n; i++) {
        fac[i] = fac[i - 1] * i;
        if (i > 1) iv[i] = -(MOD / i) * iv[MOD % i];
        ifac[i] = ifac[i - 1] * iv[i];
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

constexpr unsigned MO = 998244353U;
constexpr unsigned MO2 = 2U * MO;
constexpr int FFT_MAX = 23;
// AVX2 Montgomery / block FPS: QedDust413 & Killer_joke.
#pragma GCC push_options
#pragma GCC target("avx2")
#pragma GCC optimize("O3", "unroll-loops")

namespace PolyFast {
using i64 = int64_t;
using u32 = uint32_t;
using u64 = uint64_t;
using idt = int;
constexpr u32 M = 998244353;
typedef unsigned u32x8 __attribute__((vector_size(32), may_alias));
typedef ull u64x4 __attribute__((vector_size(32), may_alias));
using I256 = __m256i;

inline u64x4 fus_mul(u32x8 x, u32x8 y) {
    return (u64x4)_mm256_mul_epu32((I256)x, (I256)y);
}

inline u32x8 swaplohi128(u32x8 x) {
    return (u32x8)_mm256_permute2x128_si256((I256)x, (I256)x, 1);
}

template <int typ>
inline u32x8 shuffle(u32x8 x) {
    return (u32x8)_mm256_shuffle_epi32((I256)x, typ);
}

template <int typ>
inline u32x8 blend(u32x8 x, u32x8 y) {
    return (u32x8)_mm256_blend_epi32((I256)x, (I256)y, typ);
}

inline u32x8& x8(u32* p) {
    return *((u32x8*)p);
}

inline const u32x8& x8(const u32* p) {
    return *((u32x8*)p);
}

inline u32x8 min_u32(u32x8 x, u32x8 y) {
    return (u32x8)_mm256_min_epu32((I256)x, (I256)y);
}

constexpr u32x8 padd(u32 x) {
    return (u32x8){x, x, x, x, x, x, x, x};
}

inline u32x8 loadu_u32x8(const u32* f) {
    return (u32x8)_mm256_loadu_si256((const __m256i_u*)f);
}

inline void storeu(void* f, u32x8 x) {
    _mm256_storeu_si256((__m256i_u*)f, (I256)x);
}

constexpr u32 get_nr(u32 M) {
    u32 Iv = 1;
    for (int i = 0; i < 5; ++i) {
        Iv *= 2 - M * Iv;
    }
    return Iv;
}

constexpr idt bcl(idt x) {
    return ((x < 2) ? 1 : idt(2) << __lg(x - 1));
}

constexpr u32 R = (-M) % M, E = {}, nR = M - R, M2 = M * 2, niv = -get_nr(M), R2 = (-u64(M)) % M;

constexpr u32 shrk(u32 x) {
    return min(x, x - M);
}

constexpr u32 shrk2(u32 x) {
    return min(x, x - M2);
}

constexpr u32 dil2(u32 x) {
    return min(x, x + M2);
}

constexpr u32 reduce(u64 x) {
    return (x + u64(u32(x) * niv) * M) >> 32;
}

constexpr u32 reduce_s(u64 x) {
    return shrk(reduce(x));
}

constexpr u32 add(u32 x, u32 y) {
    return shrk2(x + y);
}

constexpr u32 sub(u32 x, u32 y) {
    return dil2(x - y);
}

constexpr u32 mul(u32 x, u32 y) {
    return reduce(u64(x) * y);
}

constexpr u32 mul_s(u32 x, u32 y) {
    return reduce_s(u64(x) * y);
}

constexpr u32 qpw(u32 a, u32 b, u32 r = R) {
    for (; b; b >>= 1, a = mul(a, a))
        if (b & 1) r = mul(r, a);
    return r;
}

constexpr u32 inv(u32 x) {
    return qpw(x, M - 2);
}

constexpr u32 dvs(u32 x, u32 y) {
    return qpw(y, M - 2, x);
}

constexpr u32 neg(u32 x) {
    return M2 - x;
}

constexpr u32 in(u32 x) {
    return mul(x, R2);
}

constexpr u32 in_s(u32 x) {
    return mul_s(x, R2);
}

constexpr u32 out(u32 x) {
    return reduce_s(x);
}

constexpr bool equals(u32 x, u32 y) {
    return out(x) == out(y);
}

constexpr void clr(u32& x) {
    x = E;
}

constexpr auto Rx8 = padd(R), Ex8 = padd(E), Mx8 = padd(M), M2x8 = padd(M2), nivx8 = padd(niv);

inline u32x8 shrk(u32x8 x) {
    return min_u32(x, x - Mx8);
}

inline u32x8 dil2(u32x8 x) {
    return min_u32(x, x + M2x8);
}

inline u32x8 shrk2(u32x8 x) {
    return min_u32(x, x - M2x8);
}

inline u32x8 add(u32x8 x, u32x8 y) {
    return shrk2(x + y);
}

inline u32x8 sub(u32x8 x, u32x8 y) {
    return dil2(x - y);
}

inline u32x8 reduce(u64x4 a, u64x4 b) {
    auto c = fus_mul(u32x8(a), nivx8), d = fus_mul(u32x8(b), nivx8);
    c = fus_mul(u32x8(c), Mx8), d = fus_mul(u32x8(d), Mx8);
    return blend<0xaa>(u32x8((a + c) >> 32), u32x8(b + d));
}

inline u32x8 mul(u32x8 x, u32x8 y) {
    return reduce(fus_mul(x, y), fus_mul(u32x8(u64x4(x) >> 32), u32x8(u64x4(y) >> 32)));
}

inline u32x8 qpw(u32x8 a, u32 b, u32x8 r = Rx8) {
    for (; b; a = mul(a, a), b /= 2) {
        if (b & 1) {
            r = mul(r, a);
        }
    }
    return r;
}

inline u32x8 inv(u32x8 x) {
    return qpw(x, M - 2);
}

inline u32x8 dvs(u32x8 x, u32x8 y) {
    return qpw(y, M - 2, x);
}

inline u32x8 mul_s(u32x8 x, u32x8 y) {
    return shrk(mul(x, y));
}

inline u32x8 neg(u32x8 x) {
    return M2x8 - x;
}

inline void clr(u32x8& x) {
    x = Ex8;
}

constexpr u32 _Amul(u32 a, u32 b, u32 c) {
    return mul(a + b, c);
}

constexpr u32 _Smul(u32 a, u32 b, u32 c) {
    return mul(a - b + M2, c);
}

inline u32x8 _Amul(u32x8 a, u32x8 b, u32x8 c) {
    return mul(a + b, c);
}

inline u32x8 _Smul(u32x8 a, u32x8 b, u32x8 c) {
    return mul(a - b + M2x8, c);
}

template <int typ>
inline u32x8 Neg(u32x8 x) {
    return blend<typ>(x, M2x8 - x);
}

constexpr u32x8 powXx8(u32 X) {
    auto X2 = mul_s(X, X), X3 = mul_s(X2, X), X4 = mul_s(X2, X2), X5 = mul_s(X4, X), X6 = mul_s(X4, X2),
         X7 = mul_s(X4, X3);
    return (u32x8){R, X, X2, X3, X4, X5, X6, X7};
}

constexpr u32 _ADmul(u32 a, u32 b, u32 c, u32 d) {
    return reduce_s(u64(a) * b + u64(c) * d);
}

inline u32x8 _ADmul(u32x8 a, u32x8 b, u32x8 c, u32x8 d) {
    return shrk(
        reduce(fus_mul(a, b) + fus_mul(c, d), fus_mul(u32x8(u64x4(a) >> 32), u32x8(u64x4(b) >> 32)) +
                                                  fus_mul(u32x8(u64x4(c) >> 32), u32x8(u64x4(d) >> 32))));
}

constexpr auto Half = shrk(inv(in(2))), nHalf = M - Half;

struct vec_v {
    u32x8 v;

    constexpr vec_v(u32 x) : v{padd(x)} {}

    constexpr operator u32() const { return v[0]; }

    constexpr operator u32x8() const { return v; }
};

template <class F, class Op>
inline void vec_op(F f, idt n, Op op) {
    idt i = 0;
    for (; i + 7 < n; i += 8) {
        op(x8(f + i));
    }
    for (; i < n; ++i) {
        op(f[i]);
    }
}

template <class F, class G, class Op>
inline void vec_op(F f, G g, idt n, Op op) {
    idt i = 0;
    for (; i + 7 < n; i += 8) {
        op(x8(f + i), x8(g + i));
    }
    for (; i < n; ++i) {
        op(f[i], g[i]);
    }
}

template <class F, class G, class H, class Op>
inline void vec_op(F f, G g, H h, idt n, Op op) {
    idt i = 0;
    for (; i + 7 < n; i += 8) {
        op(x8(f + i), x8(g + i), x8(h + i));
    }
    for (; i < n; ++i) {
        op(f[i], g[i], h[i]);
    }
}

template <class F, class G, class H, class O, class Op>
inline void vec_op(F f, G g, H h, O o, idt n, Op op) {
    idt i = 0;
    for (; i + 7 < n; i += 8) {
        op(x8(f + i), x8(g + i), x8(h + i), x8(o + i));
    }
    for (; i < n; ++i) {
        op(f[i], g[i], h[i], o[i]);
    }
}

constexpr auto _g = in(3);
constexpr auto lml = __builtin_ctz(M - 1);

struct Root {
    u32 t[lml + 1];

    constexpr Root(u32 G) : t{} {
        t[lml] = qpw(G, M >> lml);
        for (int i = lml; i > 0; --i) {
            t[i - 1] = mul_s(t[i], t[i]);
        }
    }

    constexpr u32 operator[](int i) const { return t[i]; }
};

struct Info {
    u32 rt3[lml - 2], rt3_I[lml - 2];
    // The last unused rate update at length 2^23 also needs a slot.
    u32x8 rt4ix8[lml - 2], rt4ix8_I[lml - 2];

    constexpr Info(const Root& w, const Root& wI) : rt3{}, rt3_I{}, rt4ix8{}, rt4ix8_I{} {
        auto pr = R, pr_I = R;
        for (int i = 0; i < lml - 2; pr = mul(pr, wI[i + 3]), pr_I = mul(pr_I, w[i + 3]), ++i) {
            rt3[i] = mul_s(pr, w[i + 3]), rt3_I[i] = mul_s(pr_I, wI[i + 3]);
        }
        pr = R, pr_I = R;
        for (int i = 0; i < lml - 3; pr = mul(pr, wI[i + 4]), pr_I = mul(pr_I, w[i + 4]), ++i) {
            rt4ix8[i] = powXx8(mul_s(pr, w[i + 4])), rt4ix8_I[i] = powXx8(mul_s(pr_I, wI[i + 4]));
        }
    }
};

constexpr Root rt1 = {_g}, rt1_I = {inv(_g)};
constexpr Info iab4 = {rt1, rt1_I};
constexpr auto Img = rt1[2];
constexpr auto Imgx8 = padd(Img);

template <bool strict = false>
inline void dif_2(u32& x, u32& y) {
    auto sum = add(x, y), diff = sub(x, y);
    x = sum, y = diff;
    if constexpr (strict) {
        x = shrk(x), y = shrk(y);
    }
}

template <bool strict = false>
inline void dif_4(u32& x, u32& y, u32& z, u32& w) {
    auto a = sub(x, z), b = _Smul(y, w, Img);
    x = add(x, z), y = add(y, w), z = add(a, b), w = sub(a, b), a = add(x, y), b = sub(x, y), x = a, y = b;
    if constexpr (strict) {
        x = shrk(x), y = shrk(y), z = shrk(z), w = shrk(w);
    }
}

template <bool strict = false>
inline void vec_dif_base4(u32x8* f, idt n) {
    auto L = n / 2;
    if (__builtin_ctzll(n) & 1) {
        for (idt j = 0; j < L; ++j) {
            auto x = f[j], y = f[j + L];
            f[j] = x + y, f[j + L] = x - y + M2x8;
        }
        L /= 2;
    }
    L /= 2;
    for (idt l = L * 4, k; L; l = L, L /= 4) {
        auto r = R, r2 = R, r3 = nR;
        k = 1;
        for (auto i = f; i != (f + n);
             r = mul_s(r, iab4.rt3[__builtin_ctzll(k++)]), r2 = mul_s(r, r), r3 = mul_s(r2, neg(r)), i += l) {
            auto rx8 = padd(r), r2x8 = padd(r2), r3x8 = padd(r3);
            for (auto F0 = i, F1 = F0 + L, F2 = F1 + L, F3 = F2 + L; F3 != i + l; ++F0, ++F1, ++F2, ++F3) {
                auto f0 = shrk2(*F0), f1 = mul(*F1, rx8), f2 = mul(*F2, r2x8), f3 = mul(*F3, r3x8);
                auto f1f3 = _Amul(f1, f3, Imgx8), f02 = add(f0, f2), f13 = sub(f1, f3), f_02 = sub(f0, f2);
                *F0 = f02 + f13, *F1 = f02 - f13 + M2x8, *F2 = f_02 + f1f3, *F3 = f_02 - f1f3 + M2x8;
            }
        }
    }
    constexpr u32x8 pr2 = {R, R, R, Img, R, R, R, Img},
                    pr4 = {R, R, R, R, R, rt1[3], Img, mul_s(Img, rt1[3])};
    auto rx8 = Rx8;
    for (idt i = 0; i < n; ++i) {
        auto& fi = f[i];
        fi = mul(fi, rx8), rx8 = mul_s(rx8, iab4.rt4ix8[__builtin_ctzll(~i)]);
        fi = _Amul(Neg<0xf0>(fi), swaplohi128(fi), pr4);
        fi = _Amul(Neg<0xcc>(fi), shuffle<0x4e>(fi), pr2);
        fi = sub(shuffle<0xb1>(fi), Neg<0x55>(fi));
        if constexpr (strict) {
            fi = shrk(fi);
        }
    }
}

template <u32 fx>
inline void dit_2(u32& x, u32& y) {
    constexpr auto iv2 = mul_s(inv(in(2)), fx);
    auto a = _Amul(x, y, iv2), b = _Smul(x, y, iv2);
    x = a, y = b;
}

template <u32 fx>
inline void dit_4(u32& x, u32& y, u32& z, u32& w) {
    constexpr auto iv4 = mul_s(inv(in(4)), fx), Imgi4 = mul_s(iv4, Img);
    auto a = _Amul(x, y, iv4), b = _Smul(x, y, iv4);
    x = a, y = b, a = _Amul(z, w, iv4), b = _Smul(w, z, Imgi4), z = sub(x, a), w = sub(y, b), x = add(x, a),
    y = add(y, b);
}

template <u32 fx>
inline void vec_dit_base4(u32x8* f, idt n) {
    constexpr auto nR2 = in_s(nR), M8 = (M - 1) / 8;
    constexpr u32x8 pr2 = {nR2, nR2, nR2, in(Img), nR2, nR2, nR2, in(Img)},
                    pr4 = {fx,
                           fx,
                           fx,
                           fx,
                           fx,
                           mul_s(fx, rt1_I[3]),
                           mul_s(fx, rt1_I[2]),
                           mul_s(fx, mul_s(rt1_I[2], rt1_I[3]))};
    auto rx8 = padd(M8 >> __builtin_ctzll(n));
    idt L = 1;
    for (idt i = 0; i < n; ++i) {
        auto& fi = f[i];
        fi = _Amul(Neg<0xaa>(fi), shuffle<0xb1>(fi), pr2);
        fi = _Amul(Neg<0xcc>(fi), shuffle<0x4e>(fi), pr4);
        fi = _Amul(Neg<0xf0>(fi), swaplohi128(fi), rx8);
        rx8 = mul_s(rx8, iab4.rt4ix8_I[__builtin_ctzll(~i)]);
    }
    for (idt l = L * 4, k; L < (n / 2); L = l, l *= 4) {
        auto r = R, r2 = R, r3 = R;
        k = 1;
        for (auto i = f; i != (f + n);
             r = mul_s(r, iab4.rt3_I[__builtin_ctzll(k++)]), r2 = mul_s(r, r), r3 = mul_s(r2, r), i += l) {
            auto rx8 = padd(r), r2x8 = padd(r2), r3x8 = padd(r3);
            for (auto F0 = i, F1 = F0 + L, F2 = F1 + L, F3 = F2 + L; F3 != i + l; ++F0, ++F1, ++F2, ++F3) {
                auto f0 = *F0, f1 = *F1, f2 = neg(*F2), f3 = *F3;
                auto f2f3 = _Amul(f3, f2, Imgx8), f01 = add(f0, f1), f23 = sub(f2, f3), f_01 = sub(f0, f1);
                *F0 = sub(f01, f23), *F1 = _Amul(f_01, f2f3, rx8), *F2 = _Amul(f01, f23, r2x8),
                *F3 = _Smul(f_01, f2f3, r3x8);
            }
        }
    }
    if (__builtin_ctzll(n) & 1) {
        for (idt j = 0; j < L; ++j) {
            auto x = f[j], y = f[j + L];
            f[j] = add(x, y), f[j + L] = sub(x, y);
        }
    }
}

template <bool strict = false>
inline void dif(u32* A, idt lm) {
    switch (lm) {
    case 1:
        if constexpr (strict) {
            A[0] = shrk(A[0]);
        }
        break;
    case 2:
        dif_2<strict>(A[0], A[1]);
        break;
    case 4:
        dif_4<strict>(A[0], A[1], A[2], A[3]);
        break;
    default:
        vec_dif_base4<strict>((u32x8*)A, lm / 8);
    }
}

template <u32 fx = R>
inline void dit(u32* A, idt lm) {
    switch (lm) {
    case 1:
        if constexpr (!equals(fx, R)) {
            A[0] = mul(A[0], fx);
        }
        break;
    case 2:
        dit_2<fx>(A[0], A[1]);
        break;
    case 4:
        dit_4<fx>(A[0], A[1], A[2], A[3]);
        break;
    default:
        vec_dit_base4<fx>((u32x8*)A, lm / 8);
    }
}

inline u32* alc(idt n) {
    auto p = new (align_val_t(32)) u32[n];
    return p;
}

inline void fre(u32* p) {
    ::operator delete[](p, align_val_t(32));
}

template <class T, idt al>
struct Alloc {
    typedef T value_type;

    T* allocate(idt n) { return new (align_val_t(al)) T[n]; }

    template <class Jok>
    struct rebind {
        using other = Alloc<Jok, al>;
    };

    void deallocate(T* p, idt) { ::operator delete[](p, align_val_t(al)); }
};

using vec = vector<u32, Alloc<u32, 32>>;

template <class T>
inline T* cpy(T* f, const T* g, idt n) {
    return (T*)memcpy(f, g, n * sizeof(T));
}

template <class T>
inline T* clr(T* f, idt n) {
    return (T*)memset(f, 0, n * sizeof(T));
}

void dot(u32* f, const u32* g, idt n) {
    vec_op(f, g, n, [](auto& fi, auto& gi) { fi = mul(fi, gi); });
}

void dot(u32* f, const u32* g, const u32* h, idt n) {
    vec_op(f, g, h, n, [](auto& fi, auto& gi, auto& hi) { return fi = mul(gi, hi); });
}

void add(u32* f, const u32* g, idt n) {
    vec_op(f, g, n, [](auto& fi, auto& gi) { fi = add(fi, gi); });
}

void add(u32* f, const u32* g, const u32* h, idt n) {
    vec_op(f, g, h, n, [](auto& fi, auto& gi, auto& hi) { return fi = add(gi, hi); });
}

void sub(u32* f, const u32* g, idt n) {
    vec_op(f, g, n, [](auto& fi, auto& gi) { fi = sub(fi, gi); });
}

void sub(u32* f, const u32* g, const u32* h, idt n) {
    vec_op(f, g, h, n, [](auto& fi, auto& gi, auto& hi) { return fi = sub(gi, hi); });
}

void vec_multi_iv(u32x8* f, const u32x8* g, idt n) {
    if (n == 0) {
        return;
    }
    f[0] = g[0];
    for (idt i = 1; i < n; ++i) {
        f[i] = mul(f[i - 1], g[i]);
    }
    f[n - 1] = inv(f[n - 1]);
    for (auto i = n - 1; i; --i) {
        auto ivi = f[i];
        f[i] = mul(ivi, f[i - 1]), f[i - 1] = mul(ivi, g[i]);
    }
}

template <u32 fx = R>
inline void conv(u32* f, u32* g, idt lm) {
    dif(f, lm), dif(g, lm), dot(f, g, lm), dit<fx>(f, lm);
}

template <class V, idt alz = 16>
struct Table {
    using T = typename V::value_type;
    function<void(T*, idt, idt)> f;
    mutable V v;

    template <class F>
    Table(F f) : f{f} {}

    const T* raw() const { return v.data(); }

    const T* rsv(idt l) const {
        int ol = v.size();
        if (l > ol) {
            l = max((l + alz - 1) & -alz, ol * 2), v.resize(l), f(v.data(), ol, l);
        }
        return raw();
    }

    const T& operator[](idt pos) const { return rsv(pos + 1)[pos]; }
};

Table<vec> Id =
               [](u32* f, idt l, idt r) {
                   for (; l < 8; ++l) {
                       f[l] = in(l);
                   }
                   for (auto i = l; i < r; i += 8) {
                       x8(f + i) = add(x8(f + i - 8), padd(in(8)));
                   }
               },
           Iv = [](u32* f, idt l, idt r) {
               auto id = Id.rsv(r);
               if (l < 8) {
                   x8(f) = inv(x8(id)), l = 8;
               }
               vec_multi_iv((u32x8*)(f + l), (const u32x8*)(id + l), (r - l) / 8);
           };

void inv(u32* f, const u32* g, idt n) {
    auto lm = bcl(n);
    auto o = alc(lm * 2), h = o + lm;
    f[0] = inv(g[0]);
    for (idt t = 2, m = 1, xl; t <= lm; m = t, t *= 2) {
        xl = min(n, t), clr(cpy(o, g, xl) + xl, t - xl), clr(cpy(h, f, m) + m, m), conv(o, h, t);
        clr(o, m), dif(o, t), dot(o, h, t), dit<nR>(o, t), cpy(f + m, o + m, xl - m);
    }
    fre(o);
}

void quo(u32* f, const u32* g, const u32* h, idt n) {
    if (n <= 64) {
        auto lm = bcl(n * 2);
        auto o = alc(lm * 2), s = o + lm;
        inv(o, h, n), clr(o + n, lm - n), cpy(s, g, n), clr(s + n, lm - n), conv(o, s, lm), cpy(f, o, n),
            fre(o);
        return;
    }
    auto bn = bcl(n) / 16, bt = (n + bn - 1) / bn, bn2 = bn * 2;
    auto o = alc(bn2), A = alc(bn2);
    inv(o, h, bn), clr(o + bn, bn), clr(cpy(A, g, bn) + bn, bn), conv(A, o, bn2);
    auto Nh = alc(bn2 * bt), nh = Nh, Nf = alc(bn2 * (bt - 1)), nf = Nf;
    cpy(f, A, bn), clr(cpy(nh, h, bn) + bn, bn), dif(nh, bn2);
    for (idt ds = bn, xl; ds < n; ds += bn) {
        xl = min(bn, n - ds), nh += bn2;
        clr(cpy(nh, h + ds, xl) + xl, bn2 - xl), dif(nh, bn2);
        clr(cpy(nf, f + ds - bn, bn) + bn, bn), dif<1>(nf, bn2), clr(A, bn2), nf += bn2;
        auto nH = nh, nF = Nf, nH1 = nH - bn2;
        for (idt dj = 0; dj < ds; dj += bn, nH -= bn2, nH1 -= bn2, nF += bn2) {
            for (idt i = 0; i < bn; i += 8) {
                x8(A + i) = sub(x8(A + i), _Amul(x8(nH + i), x8(nH1 + i), x8(nF + i)));
            }
            for (idt i = bn; i < bn2; i += 8) {
                x8(A + i) = sub(x8(A + i), _Smul(x8(nH + i), x8(nH1 + i), x8(nF + i)));
            }
        }
        dit(A, bn2), clr(A + bn, bn), add(A, g + ds, xl), dif(A, bn2), dot(A, o, bn2), dit(A, bn2),
            cpy(f + ds, A, xl);
    }
    fre(o), fre(A), fre(Nh), fre(Nf);
}

void ln(u32* f, const u32* g, idt n) {
    dot(f, Id.rsv(n), g, n), quo(f, f, g, n), dot(f, Iv.rsv(n), n);
}

template <bool c_inv>
void __expi(u32* f, u32* h, const u32* g, idt n) {
    f[0] = h[0] = R;
    if (n == 1) {
        return;
    }
    auto lm = bcl(n);
    auto id = Id.rsv(lm), iv = Iv.rsv(lm);
    auto o = alc(lm * 3), A = o + lm, B = A + lm;
    clr(A, lm), A[0] = A[1] = R;
    for (idt t = 2, m = 1, xl; t <= lm; m = t, t *= 2) {
        xl = min(n, t), dot(o, id, g, m), dif(o, m), dot(o, A, m), dit(o, m);
        dot(o + m, f, id, m);
        vec_op(o + m, o, m, [](auto& fi, auto& gi) { fi = sub(fi, gi), clr(gi); }), dif(o, t);
        clr(cpy(B, h, m) + m, m), dif(B, t), dot(o, B, t), dit(o, t), dot(clr(o, m) + m, iv + m, m);
        sub(o + m, g + m, xl - m), dif(o, t), dot(A, o, t), dit<nR>(A, t), cpy(f + m, A + m, xl - m);
        if (c_inv || (t != lm)) {
            cpy(A, f, m), dif(A, min(t * 2, lm)), dot(o, A, B, t), dit(o, t), clr(o, m);
            dif(o, t), dot(o, B, t), dit<nR>(o, t), cpy(h + m, o + m, xl - m);
        }
    }
    fre(o);
}

void exp(u32* f, const u32* g, idt n) {
    if (n <= 64) {
        auto p = alc(n);
        return __expi<false>(f, p, g, n), fre(p);
    }
    auto bn = bcl(n) / 16, bt = (n + bn - 1) / bn, bn2 = bn * 2;
    auto o = alc(bn2), h = alc(bn2);
    auto id = Id.rsv(n), iv = Iv.rsv(n);
    __expi<true>(f, h, g, bn), clr(h + bn, bn), dif(h, bn2);
    auto Ng = alc(bn2 * bt), ng = Ng, Nf = alc(bn2 * (bt - 1)), nf = Nf;
    dot(ng, g, id, bn), clr(ng + bn, bn), dif(ng, bn2);
    for (idt ds = bn, xl; ds < n; ds += bn) {
        xl = min(bn, n - ds), ng += bn2, dot(ng, g + ds, id + ds, xl), clr(ng + xl, bn2 - xl), dif(ng, bn2);
        clr(cpy(nf, f + ds - bn, bn) + bn, bn), dif<1>(nf, bn2), clr(o, bn2), nf += bn2;
        auto nG = ng, nF = Nf, nG1 = nG - bn2;
        for (idt dj = 0; dj < ds; dj += bn, nG -= bn2, nG1 -= bn2, nF += bn2) {
            for (idt i = 0; i < bn; i += 8) {
                x8(o + i) = sub(x8(o + i), _Amul(x8(nG + i), x8(nG1 + i), x8(nF + i)));
            }
            for (idt i = bn; i < bn2; i += 8) {
                x8(o + i) = sub(x8(o + i), _Smul(x8(nG + i), x8(nG1 + i), x8(nF + i)));
            }
        }
        dit(o, bn2), clr(o + bn, bn), dif(o, bn2), dot(o, h, bn2), dit<nR>(o, bn2);
        dot(o, iv + ds, xl), clr(o + xl, bn2 - xl), dif(o, bn2), dot(o, Nf, bn2), dit(o, bn2),
            cpy(f + ds, o, xl);
    }
    fre(o), fre(h), fre(Ng), fre(Nf);
}

template <bool c_inv>
void __sqrti(u32* f, u32* h, const u32* g, idt n) {
    auto lm = bcl(n);
    auto o = alc(lm * 3), H = o + lm, F = H + lm;
    f[0] = h[0] = F[0] = R;
    for (idt t = 2, m = 1, xl; t <= lm; m = t, t *= 2) {
        xl = min(t, n), dot(F, F, m), dit(F, m);
        vec_op(F, F + m, g, g + m, m,
               [](auto& a0, auto& a1, auto& b0, auto& b1) { a1 = sub(sub(a0, b0), b1), clr(a0); });
        clr(cpy(H, h, m) + m, m), conv<nHalf>(F, H, t), cpy(f + m, F + m, xl - m);
        if (c_inv || (t != lm)) {
            dif(cpy(o, f, t), t), cpy(F, o, t), dot(o, H, t), dit(o, t), dif(clr(o, m), t), dot(o, H, t),
                dit<nR>(o, t), cpy(h + m, o + m, xl - m);
        }
    }
    fre(o);
}

void sqrt(u32* f, const u32* g, idt n) {
    if (n <= 64) {
        auto p = alc(n);
        return __sqrti<false>(f, p, g, n), fre(p);
    }
    auto bn = bcl(n) / 16, bt = (n + bn - 1) / bn, bn2 = bn * 2;
    auto o = alc(bn2), jok = alc(bn2);
    __sqrti<true>(f, o, g, bn), clr(o + bn, bn), dif(o, bn2);
    auto Nf = alc(bn2 * (bt - 1)), nf = Nf;
    for (idt ds = bn, xl; ds < n; ds += bn) {
        xl = min(bn, n - ds), clr(cpy(nf, f + ds - bn, bn) + bn, bn), dif<1>(nf, bn2), nf += bn2;
        auto nF = nf, nF1 = nf - bn2, NF = Nf;
        for (idt i = 0; i < bn; i += 8) {
            x8(jok + i) = neg(mul(x8(nF1 + i), x8(NF + i)));
        }
        for (idt i = bn; i < bn2; i += 8) {
            x8(jok + i) = mul(x8(nF1 + i), x8(NF + i));
        }
        for (idt dj = bn; nF -= bn2, nF1 -= bn2, NF += bn2, dj < ds; dj += bn) {
            for (idt i = 0; i < bn; i += 8) {
                x8(jok + i) = sub(x8(jok + i), _Amul(x8(nF1 + i), x8(nF + i), x8(NF + i)));
            }
            for (idt i = bn; i < bn2; i += 8) {
                x8(jok + i) = sub(x8(jok + i), _Smul(x8(nF + i), x8(nF1 + i), x8(NF + i)));
            }
        }
        dit<nR>(jok, bn2), clr(jok + bn, bn), sub(jok, g + ds, xl), dif(jok, bn2), dot(jok, o, bn2),
            dit<nHalf>(jok, bn2), cpy(f + ds, jok, xl);
    }
    fre(o), fre(jok), fre(Nf);
}

vec read(const mint* f, int n, int l) {
    static_assert(sizeof(mint) == sizeof(u32));
    vec a(l);
    int i = 0;
    for (; i + 7 < n; i += 8) {
        auto x = (u32x8)_mm256_loadu_si256((const __m256i_u*)(f + i));
        x8(a.data() + i) = mul(x, padd(R2));
    }
    for (; i < n; i++)
        a[i] = in(f[i].x);
    return a;
}

void write(mint* f, const u32* a, int n) {
    int i = 0;
    for (; i + 7 < n; i += 8)
        storeu(f + i, shrk(mul(x8(a + i), padd(1))));
    for (; i < n; i++)
        f[i].x = out(a[i]);
}
} // namespace PolyFast

#pragma GCC pop_options

void fft(mint* a, int n) {
    assert(n > 0 && !(n & (n - 1)) && n <= (1 << FFT_MAX));
    auto b = PolyFast::read(a, n, n);
    PolyFast::dif(b.data(), n);
    PolyFast::write(a, b.data(), n);
}

void ifft(mint* a, int n) {
    assert(n > 0 && !(n & (n - 1)) && n <= (1 << FFT_MAX));
    auto b = PolyFast::read(a, n, n);
    PolyFast::dit(b.data(), n);
    PolyFast::write(a, b.data(), n);
}

void fft(poly& a) {
    fft(a.data(), a.size());
}

void ifft(poly& a) {
    ifft(a.data(), a.size());
}

// AVX-512 incomplete NTT: the last 16 points use local convolution.
#pragma GCC push_options
#pragma GCC target("avx512f")
#pragma GCC optimize("O3")

namespace PolyFast512 {
using u32 = uint32_t;
using u64 = uint64_t;
using idt = size_t;
using I128 = __m128i;
using I256 = __m256i;
using I512 = __m512i;

struct Mont {
    u32 M, M2, niv, R, R2;
    Mont() = default;

    Mont(u32 m) : M{m}, M2{m * 2}, niv{2 + m}, R{-m % m}, R2((-u64(m)) % m) {
        for (u32 i = 0; i < 4; ++i) {
            niv *= 2 + m * niv;
        }
    }

    template <bool cond = true>
    u32 shr(u32 x) const {
        if constexpr (cond) {
            return min(x, x - M);
        }
        return x;
    }

    u32 shr2(u32 x) const { return min(x, x - M2); }

    u32 dil(u32 x) const { return min(x, x + M); }

    u32 dil2(u32 x) const { return min(x, x + M2); }

    u32 reduce(u64 x) const { return (x + u64(u32(x) * niv) * M) >> 32; }

    template <bool shrk = false>
    u32 mul(u32 x, u32 y) const {
        return shr<shrk>(reduce(u64(x) * y));
    }

    template <bool shrk = false>
    u32 qpw(u32 a, u32 b, u32 r) const {
        for (; b; b >>= 1, a = mul(a, a)) {
            b& 1 ? r = mul(r, a) : r;
        }
        return shr<shrk>(r);
    }

    template <bool shrk = false>
    u32 qpw(u32 a, u32 b) const {
        return qpw<shrk>(a, b, R);
    }

    template <bool shrk = false>
    u32 inv(u32 a) const {
        return qpw<shrk>(a, M - 2);
    }

    template <bool shrk = false>
    u32 in(u32 x) const {
        return mul<shrk>(x, R2);
    }

    u32 add(u32 x, u32 y) const { return shr2(x + y); }

    u32 sub(u32 x, u32 y) const { return dil2(x - y); }

    u32 Ladd(u32 x, u32 y) const { return x + y; }

    u32 Lsub(u32 x, u32 y) const { return x + M2 - y; }

    u32 neg(u32 x) const { return M2 - x; }
};

struct Mont16 {
    I512 M, M2, niv;
    Mont16() = default;

    Mont16(Mont mt)
        : M{_mm512_set1_epi32(mt.M)}, M2{_mm512_set1_epi32(mt.M2)}, niv{_mm512_set1_epi32(mt.niv)} {}

    template <bool cond = true>
    I512 shr(I512 x) const {
        if constexpr (cond) {
            return _mm512_min_epu32(x, _mm512_sub_epi32(x, M));
        }
        return x;
    }

    I512 shr2(I512 x) const { return _mm512_min_epu32(x, _mm512_sub_epi32(x, M2)); }

    I512 dil(I512 x) const { return _mm512_min_epu32(x, _mm512_add_epi32(x, M)); }

    I512 dil2(I512 x) const { return _mm512_min_epu32(x, _mm512_add_epi32(x, M2)); }

    I512 _mul_hi(I512 x, I512 y) const {
        I512 a = _mm512_mul_epu32(x, y);
        return _mm512_add_epi64(a, _mm512_mul_epu32(_mm512_mul_epu32(a, niv), M));
    }

    template <bool shrk = false>
    I512 mul(I512 x, I512 y) const {
        I512 a = _mm512_mul_epu32(x, y),
             b = _mm512_mul_epu32(_mm512_srli_epi64(x, 32), _mm512_srli_epi64(y, 32));
        I512 c = _mm512_mul_epu32(a, niv), d = _mm512_mul_epu32(b, niv);
        c = _mm512_mul_epu32(c, M), d = _mm512_mul_epu32(d, M);
        return shr<shrk>(_mm512_mask_blend_epi32(0xaaaa, _mm512_srli_epi64(_mm512_add_epi64(a, c), 32),
                                                 _mm512_add_epi64(b, d)));
    }

    template <bool shrk = false>
    I512 mul_sm(I512 x, I512 y) const {
        I512 a = _mm512_mul_epu32(x, y), b = _mm512_mul_epu32(_mm512_srli_epi64(x, 32), y);
        I512 c = _mm512_mul_epu32(a, niv), d = _mm512_mul_epu32(b, niv);
        c = _mm512_mul_epu32(c, M), d = _mm512_mul_epu32(d, M);
        return shr<shrk>(_mm512_mask_blend_epi32(0xaaaa, _mm512_srli_epi64(_mm512_add_epi64(a, c), 32),
                                                 _mm512_add_epi64(b, d)));
    }

    template <bool shrk = false>
    I512 mul_hi(I512 x, I512 y) const {
        return shr<shrk>(_mm512_srli_epi64(_mul_hi(x, y), 32));
    }

    I512 add(I512 x, I512 y) const { return shr2(_mm512_add_epi32(x, y)); }

    I512 sub(I512 x, I512 y) const { return dil2(_mm512_sub_epi32(x, y)); }

    I512 Ladd(I512 x, I512 y) const { return _mm512_add_epi32(x, y); }

    I512 Lsub(I512 x, I512 y) const { return _mm512_add_epi32(_mm512_sub_epi32(x, y), M2); }

    I512 neg(I512 x) const { return _mm512_sub_epi32(M2, x); }

    template <u32 z>
    I512 neg_m(I512 x) const {
        return _mm512_mask_sub_epi32(x, z, M2, x);
    }
};

inline u32* alc(idt n) {
    return new (align_val_t(64)) u32[n];
}

inline void fre(u32* p) {
    ::operator delete[](p, align_val_t(64));
}

template <class T>
inline T* cpy(T* f, const T* g, idt n) {
    return (T*)memcpy(f, g, n * sizeof(T));
}

template <class T>
inline T* clr(T* f, idt n) {
    return (T*)memset(f, 0, n * sizeof(T));
}

constexpr u32 mxlg = 26, _lg_iter_thre = 6;

struct NTT {
    Mont mt;
    u32 RT1[mxlg]{};
    Mont16 ms;
    alignas(32) array<u64, 4> rt3[mxlg - 6]{}, rt3i[mxlg - 6]{};
    alignas(32) array<u64, 4> st[(mxlg - _lg_iter_thre) >> 1]{};
    alignas(32) array<u64, 4> st2[_lg_iter_thre >> 1]{}, bwb{};
    I512 imgx16;
    alignas(64) static constexpr u32 idx[] = {0, 2, 0, 4, 0, 2, 0, 4, 0, 2, 0, 4, 0, 2, 0, 4},
                                     id2x[] = {8, 0, 9, 1, 10, 2, 11, 3, 12, 4, 13, 5, 14, 6, 15, 7},
                                     id2i[] = {0, 2, 4, 6, 8, 10, 12, 14, 1, 3, 5, 7, 9, 11, 13, 15};
    NTT() = default;

    NTT(u32 M, u32 k, u32 _g) : mt{M}, ms{mt} {
        u32 rt1[mxlg - 1], rt1i[mxlg - 1];
        rt1[k - 2] = _g, rt1i[k - 2] = mt.inv(_g);
        for (u32 i = k - 2; i > 0; --i) {
            rt1[i - 1] = mt.mul(rt1[i], rt1[i]);
            rt1i[i - 1] = mt.mul(rt1i[i], rt1i[i]);
        }
        for (u32 i = 1; i <= k; ++i) {
            RT1[i - 1] = mt.qpw<true>(_g, 3 << (k - i));
        }
        u32 pr = mt.R, pri = mt.R;
        bwb = {mt.R, mt.R, mt.M - mt.R};
        for (u32 i = 0; i < k - 6; pr = mt.mul(pr, rt1i[i + 1]), pri = mt.mul(pri, rt1[i + 1]), ++i) {
            u32 r = mt.mul<true>(pr, rt1[i + 1]), ri = mt.mul<true>(pri, rt1i[i + 1]);
            u32 r2 = mt.mul<true>(r, r), r2i = mt.mul<true>(ri, ri);
            u32 r3 = mt.mul<true>(r, r2), r3i = mt.mul<true>(ri, r2i);
            rt3[i] = {r, r2, r3}, rt3i[i] = {ri, r2i, r3i};
        }
        u32 w[8], wi[8];
        w[0] = mt.R, wi[0] = mt.R;
        for (u32 i = 0; i < 3; ++i) {
            pr = rt1[i], pri = rt1i[i];
            for (u32 j = 1 << i, k = 0; k < j; ++k) {
                w[j + k] = mt.mul<true>(w[k], pr);
                wi[j + k] = mt.mul<true>(wi[k], pri);
            }
        }
        imgx16 = _mm512_set1_epi32(w[1]);
    }

    template <bool first>
    static void forward4(I512* p0, I512* p1, I512* p2, I512* p3, I512 img, I512 r1, I512 r2, I512 nr3,
                         const Mont16& ms) {
        if constexpr (first) {
            //in : [0,2mod)
            auto f1 = _mm512_load_si512(p1);
            auto f3 = _mm512_load_si512(p3);
            auto g1 = ms.add(f1, f3);
            auto g3 = ms.mul_sm(ms.Lsub(f1, f3), img);
            auto f0 = _mm512_load_si512(p0);
            auto f2 = _mm512_load_si512(p2);
            auto g0 = ms.add(f0, f2);
            auto g2 = ms.sub(f0, f2);
            _mm512_store_si512(p0, ms.add(g0, g1));
            _mm512_store_si512(p1, ms.Lsub(g0, g1));
            _mm512_store_si512(p2, ms.Ladd(g2, g3));
            _mm512_store_si512(p3, ms.Lsub(g2, g3));
            return;
        }
        //in : [0,4mod)
        auto f1 = ms.mul_sm(_mm512_load_si512(p1), r1);
        auto nf3 = ms.mul_sm(_mm512_load_si512(p3), nr3);
        auto g1 = ms.sub(f1, nf3);
        auto f0 = ms.shr2(_mm512_load_si512(p0));
        auto f2 = ms.mul_sm(_mm512_load_si512(p2), r2);
        auto g3 = ms.mul_sm(ms.Ladd(f1, nf3), img);
        auto g0 = ms.add(f0, f2);
        auto g2 = ms.sub(f0, f2);
        _mm512_store_si512(p0, ms.Ladd(g0, g1));
        _mm512_store_si512(p1, ms.Lsub(g0, g1));
        _mm512_store_si512(p2, ms.Ladd(g2, g3));
        _mm512_store_si512(p3, ms.Lsub(g2, g3));
    }

    template <bool first>
    void dif4(I512* f, idt lm, idt ix) {
        const auto ms = this->ms;
        if (lm <= (idt(1) << _lg_iter_thre)) {
            u32 p = 0;
            auto id = _mm512_load_si512(idx), img = imgx16;
            idt l = lm, L = lm >> 2, yk = ix;
            for (; L; l = L, L >>= 2, ++p, yk <<= 2) {
                if constexpr (first) {
                    st2[p] = bwb;
                }
                auto rt = _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(st2 + p)));
                for (idt i = 0, k = yk; i < lm; i += l, ++k) {
                    auto r1 = _mm512_permutexvar_epi32(id, rt);
                    auto r2 = _mm512_shuffle_epi32(r1, _MM_PERM_BBBB);
                    auto nr3 = _mm512_shuffle_epi32(r1, _MM_PERM_DDDD);
                    I512 tr =
                        _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(rt3 + __builtin_ctzll(~k))));
                    rt = ms.mul_hi<true>(rt, tr);
                    for (idt j = 0; j < L; ++j) {
                        forward4<false>(f + i + j + L * 0, f + i + j + L * 1, f + i + j + L * 2,
                                        f + i + j + L * 3, img, r1, r2, nr3, ms);
                    }
                }
                _mm256_store_si256((I256*)(st2 + p), _mm512_castsi512_si256(rt));
            }

            return;
        }
        idt qlm = lm >> 2;
        const u32 p = (__builtin_ctzll(lm) - _lg_iter_thre - 1) >> 1;
        if constexpr (first) {
            st[p] = bwb;
        }
        auto rt = _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(st + p)));
        auto r1 = _mm512_permutexvar_epi32(_mm512_load_si512(idx), rt), img = imgx16;
        auto r2 = _mm512_shuffle_epi32(r1, _MM_PERM_BBBB), nr3 = _mm512_shuffle_epi32(r1, _MM_PERM_DDDD);
        I512 tr = _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(rt3 + __builtin_ctzll(~ix))));
        _mm256_store_si256((I256*)(st + p), _mm512_castsi512_si256(ms.mul_hi<true>(rt, tr)));
        for (idt j = 0; j < qlm; ++j) {
            forward4<first>(f + j + qlm * 0, f + j + qlm * 1, f + j + qlm * 2, f + j + qlm * 3, img, r1, r2,
                            nr3, ms);
        }
        dif4<first>(f + qlm * 0, qlm, ix << 2 | 0);
        dif4<false>(f + qlm * 1, qlm, ix << 2 | 1);
        dif4<false>(f + qlm * 2, qlm, ix << 2 | 2);
        dif4<false>(f + qlm * 3, qlm, ix << 2 | 3);
    }

    void dif(I512* f, idt n) {
        if (__builtin_ctzll(n) & 1) {
            const auto ms = this->ms;
            n >>= 1;
            for (idt i = 0; i < n; ++i) {
                auto x = _mm512_load_si512(f + i), y = _mm512_load_si512(f + n + i);
                _mm512_store_si512(f + i, ms.add(x, y)), _mm512_store_si512(f + n + i, ms.Lsub(x, y));
            }
            dif4<true>(f, n, 0), dif4<false>(f + n, n, 1);
        } else {
            dif4<true>(f, n, 0);
        }
    }

    template <bool first, bool shrk = false>
    static void inverse4(I512* p0, I512* p1, I512* p2, I512* p3, I512 img, I512 r1, I512 r2, I512 nr3,
                         const Mont16& ms) {
        if constexpr (first) {
            auto f2 = _mm512_load_si512(p2);
            auto f3 = _mm512_load_si512(p3);
            auto g3 = ms.mul_sm(ms.Lsub(f3, f2), img);
            auto g2 = ms.add(f2, f3);
            auto f0 = _mm512_load_si512(p0);
            auto f1 = _mm512_load_si512(p1);
            auto g0 = ms.add(f0, f1);
            auto g1 = ms.sub(f0, f1);
            _mm512_store_si512(p0, ms.shr<shrk>(ms.add(g0, g2)));
            _mm512_store_si512(p1, ms.shr<shrk>(ms.add(g1, g3)));
            _mm512_store_si512(p2, ms.shr<shrk>(ms.sub(g0, g2)));
            _mm512_store_si512(p3, ms.shr<shrk>(ms.sub(g1, g3)));
            return;
        }
        auto f0 = _mm512_load_si512(p0);
        auto f1 = _mm512_load_si512(p1);
        auto nf2 = ms.neg(_mm512_load_si512(p2));
        auto f3 = _mm512_load_si512(p3);
        auto g0 = ms.add(f0, f1);
        auto ng2 = ms.sub(nf2, f3);
        auto g3 = ms.mul_sm(ms.Ladd(nf2, f3), img);
        _mm512_store_si512(p2, ms.mul_sm<shrk>(ms.Ladd(g0, ng2), r2));
        _mm512_store_si512(p0, ms.shr<shrk>(ms.sub(g0, ng2)));
        auto g1 = ms.sub(f0, f1);
        _mm512_store_si512(p1, ms.mul_sm<shrk>(ms.Ladd(g1, g3), r1));
        _mm512_store_si512(p3, ms.mul_sm<shrk>(ms.Lsub(g3, g1), nr3));
    }

    template <bool first, bool shrk = false>
    void dit4(I512* f, idt lm, idt ix) {
        const auto ms = this->ms;
        if (lm <= (idt(1) << _lg_iter_thre)) {
            idt yk = ix << __builtin_ctzll(lm);

            auto id = _mm512_load_si512(idx), img = imgx16;
            u32 p = 0;
            idt l = 4, L = 1;
            for (; yk >>= 2, L < lm; L = l, l <<= 2, ++p) {
                if constexpr (first) {
                    st2[p] = bwb;
                }
                auto rt = _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(st2 + p)));
                for (idt i = 0, k = yk; i < lm; i += l, ++k) {
                    auto r1 = _mm512_permutexvar_epi32(id, rt);
                    auto r2 = _mm512_shuffle_epi32(r1, _MM_PERM_BBBB);
                    auto nr3 = _mm512_shuffle_epi32(r1, _MM_PERM_DDDD);
                    I512 tr =
                        _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(rt3i + __builtin_ctzll(~k))));
                    rt = ms.mul_hi<true>(rt, tr);
                    for (idt j = 0; j < L; ++j) {
                        inverse4<false>(f + i + j + L * 0, f + i + j + L * 1, f + i + j + L * 2,
                                        f + i + j + L * 3, img, r1, r2, nr3, ms);
                    }
                }
                _mm256_store_si256((I256*)(st2 + p), _mm512_castsi512_si256(rt));
            }
            if constexpr (shrk) {
                for (idt i = 0; i < lm; ++i) {
                    _mm512_store_si512(f + i, ms.shr(_mm512_load_si512(f + i)));
                }
            }
            return;
        }
        idt qlm = lm >> 2;
        dit4<first>(f + qlm * 0, qlm, ix << 2 | 0);
        dit4<false>(f + qlm * 1, qlm, ix << 2 | 1);
        dit4<false>(f + qlm * 2, qlm, ix << 2 | 2);
        dit4<false>(f + qlm * 3, qlm, ix << 2 | 3);
        const u32 p = (__builtin_ctzll(lm) - _lg_iter_thre - 1) >> 1;
        if constexpr (first) {
            st[p] = bwb;
        }
        auto rt = _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(st + p)));
        auto r1 = _mm512_permutexvar_epi32(_mm512_load_si512(idx), rt), img = imgx16;
        auto r2 = _mm512_shuffle_epi32(r1, _MM_PERM_BBBB), nr3 = _mm512_shuffle_epi32(r1, _MM_PERM_DDDD);
        I512 tr = _mm512_zextsi256_si512(_mm256_load_si256((const I256*)(rt3i + __builtin_ctzll(~ix))));
        _mm256_store_si256((I256*)(st + p), _mm512_castsi512_si256(ms.mul_hi<true>(rt, tr)));
        for (idt j = 0; j < qlm; ++j) {
            inverse4<first, shrk>(f + j + qlm * 0, f + j + qlm * 1, f + j + qlm * 2, f + j + qlm * 3, img, r1,
                                  r2, nr3, ms);
        }
    }

    template <bool shrk = false>
    void dit(I512* f, idt n) {

        if (__builtin_ctzll(n) & 1) {
            n >>= 1;
            dit4<true>(f, n, 0), dit4<false>(f + n, n, 1);
            const auto ms = this->ms;
            for (idt i = 0; i < n; ++i) {
                auto x = _mm512_load_si512(f + i), y = _mm512_load_si512(f + n + i);
                _mm512_store_si512(f + i, ms.shr<shrk>(ms.add(x, y)));
                _mm512_store_si512(f + n + i, ms.shr<shrk>(ms.sub(x, y)));
            }
        } else {
            dit4<true, shrk>(f, n, 0);
        }
    }

    //mod x^16-w
    static void conv16(I512* a, I512* b, I512 w, I512 fx, const Mont16& ms) {
        auto aa = ms.shr(ms.shr2(_mm512_load_si512(a))), bb = ms.mul_sm<true>(_mm512_load_si512(b), fx);
        auto ix = _mm512_set1_epi64(u64(8) << 32), al1 = _mm512_set1_epi32(1);
        auto a1 = _mm512_permutexvar_epi32(_mm512_load_si512(id2x), aa),
             a0 = _mm512_shuffle_epi32(a1, _MM_PERM_CDAB);
        auto a1w = ms.mul_sm<true>(a1, w), a0w = _mm512_shuffle_epi32(a1w, _MM_PERM_CDAB);
        auto res0 = _mm512_setzero_si512(), res1 = _mm512_setzero_si512();
        auto res2 = _mm512_setzero_si512(), res3 = _mm512_setzero_si512();
// alignr needs an immediate shift; this unroll is required.
#pragma GCC unroll 8
        for (u32 i = 0; i < 8; ++i) {
            auto b0 = _mm512_permutexvar_epi32(ix, bb), b1 = _mm512_shuffle_epi32(b0, _MM_PERM_CDAB);
            //i,i+8 i+8,i
            auto pr1 = (i == 0) ? a1 : _mm512_alignr_epi64(a1, a0, 8 - i);
            auto pr2 = (i == 0) ? a0 : _mm512_alignr_epi64(a0, a1w, 8 - i);
            auto pr3 = (i == 0) ? a1w : _mm512_alignr_epi64(a1w, a0w, 8 - i);
            res0 = _mm512_add_epi64(res0, _mm512_mul_epu32(b0, pr2));
            res1 = _mm512_add_epi64(res1, _mm512_mul_epu32(b0, pr1));
            res2 = _mm512_add_epi64(res2, _mm512_mul_epu32(b1, pr3));
            res3 = _mm512_add_epi64(res3, _mm512_mul_epu32(b1, pr2));
            ix = _mm512_add_epi32(ix, al1);
        }
        res0 = _mm512_add_epi64(res0, res2), res1 = _mm512_add_epi64(res1, res3);
        res2 = _mm512_sub_epi64(res0, ms.M2), res3 = _mm512_sub_epi64(res1, ms.M2);
        res0 = _mm512_min_epu64(res0, res2), res1 = _mm512_min_epu64(res1, res3);
        res2 = _mm512_mul_epu32(res0, ms.niv), res3 = _mm512_mul_epu32(res1, ms.niv);
        res2 = _mm512_mul_epu32(res2, ms.M), res3 = _mm512_mul_epu32(res3, ms.M);
        res0 = _mm512_add_epi64(res0, res2), res1 = _mm512_add_epi64(res1, res3);
        res0 = _mm512_mask_blend_epi32(0xaaaa, _mm512_srli_epi64(res0, 32), res1);
        _mm512_store_si512(a, _mm512_permutexvar_epi32(_mm512_load_si512(id2i), ms.shr2(res0)));
    }

    void dot_I512(I512* a, const I512* b, idt lm) {
        const auto ms = this->ms;
        for (idt i = 0; i < lm; ++i) {
            _mm512_store_si512(a + i, ms.mul(_mm512_load_si512(a + i), _mm512_load_si512(b + i)));
        }
    }

    void dot(I512* a, I512* b, idt lm) {
        u32 R = mt.R;
        const auto ms = this->ms;
        const auto fx = mt.in<true>(mt.in(mt.M - ((mt.M - 1) >> (__builtin_ctzll(lm)))));
        for (idt i = 0; i < lm; ++i) {
            conv16(a + i, b + i, _mm512_set1_epi32(R), _mm512_set1_epi32(fx), ms);
            R = mt.mul(R, RT1[__builtin_ctzll(~i)]);
        }
    }
};

poly mul(const poly& a, const poly& b) {
    int m = a.size() + b.size() - 1, n = 16;
    while (n < m)
        n <<= 1;
    auto f = alc(n), g = alc(n);
    for (int i = 0; i < (int)a.size(); i++)
        f[i] = a[i].x;
    for (int i = 0; i < (int)b.size(); i++)
        g[i] = b[i].x;
    clr(f + a.size(), n - a.size());
    clr(g + b.size(), n - b.size());
    static NTT ntt{998244353, 23, 752838388};
    ntt.dif((I512*)f, n >> 4);
    ntt.dif((I512*)g, n >> 4);
    ntt.dot((I512*)f, (I512*)g, n >> 4);
    ntt.dit<true>((I512*)f, n >> 4);
    poly h(m);
    for (int i = 0; i < m; i++)
        h[i].x = f[i];
    fre(f);
    fre(g);
    return h;
}

} // namespace PolyFast512

#pragma GCC pop_options

poly operator*(const poly& f, const poly& g) {
    if (f.empty() || g.empty()) return {};
    int n = f.size() + g.size() - 1;
    assert(n <= (1 << FFT_MAX));
    if (min(f.size(), g.size()) <= 32) {
        poly h(n);
        for (int i = 0; i < (int)f.size(); i++)
            for (int j = 0; j < (int)g.size(); j++)
                h[i + j] += f[i] * g[j];
        return h;
    }
    static const bool avx512 = __builtin_cpu_supports("avx512f");
    if (avx512) return PolyFast512::mul(f, g);
    int l = PolyFast::bcl(n);
    auto a = PolyFast::read(f.data(), f.size(), l);
    auto b = PolyFast::read(g.data(), g.size(), l);
    PolyFast::conv(a.data(), b.data(), l);
    poly h(n);
    PolyFast::write(h.data(), a.data(), n);
    return h;
}

// Correlation: h[i]=sum f[i+j]*g[j]; not polynomial division.
poly operator/(poly f, poly g) {
    if (f.empty() || g.empty()) return poly(f.size());
    int m = g.size();
    reverse(g.begin(), g.end());
    g = f * g;
    for (int i = 0; i < (int)f.size(); i++)
        f[i] = g[i + m - 1];
    return f;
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
    for (mint& i : f)
        i *= x;
    return f;
}

poly operator*(mint x, poly f) {
    for (mint& i : f)
        i *= x;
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
poly inv(poly f) {
    assert(!f.empty() && f[0] && f.size() <= (1 << FFT_MAX));
    int n = f.size(), l = PolyFast::bcl(n);
    auto a = PolyFast::read(f.data(), n, l);
    PolyFast::vec b(l);
    PolyFast::inv(b.data(), a.data(), n);
    PolyFast::write(f.data(), b.data(), n);
    return f;
}

poly integ(poly f) {
    int n = f.size();
    ::init(n);
    f.resize(n + 1);
    for (int i = n; i >= 1; i--)
        f[i] = f[i - 1] * ::iv[i];
    f[0] = 0;
    return f;
}

poly diff(poly f) {
    if (f.empty()) return {};
    int n = f.size();
    for (int i = 0; i < n - 1; i++)
        f[i] = f[i + 1] * (i + 1);
    f.pop_back();
    return f;
}

// Formal logarithm; f[0]=1. Integration denominators must be invertible.
poly ln(poly f) {
    assert(!f.empty() && f[0].x == 1 && f.size() <= (1 << FFT_MAX));
    int n = f.size(), l = PolyFast::bcl(n);
    auto a = PolyFast::read(f.data(), n, l);
    PolyFast::vec b(l);
    PolyFast::ln(b.data(), a.data(), n);
    PolyFast::write(f.data(), b.data(), n);
    return f;
}

// f[0]=0; block FPS with cached transforms.
poly exp(poly f) {
    assert(!f.empty() && !f[0] && f.size() <= (1 << FFT_MAX));
    int n = f.size(), l = PolyFast::bcl(n);
    auto a = PolyFast::read(f.data(), n, l);
    PolyFast::vec b(l);
    PolyFast::exp(b.data(), a.data(), n);
    PolyFast::write(f.data(), b.data(), n);
    return f;
}

// f[0]=1; choose the square root with constant term 1.
poly sqrt(poly f) {
    assert(!f.empty() && f[0].x == 1 && f.size() <= (1 << FFT_MAX));
    int n = f.size(), l = PolyFast::bcl(n);
    auto a = PolyFast::read(f.data(), n, l);
    PolyFast::vec b(l);
    PolyFast::sqrt(b.data(), a.data(), n);
    PolyFast::write(f.data(), b.data(), n);
    return f;
}

// f=q*g+r; g.back()!=0. Unlike operator/, this is division.
void divmod(poly f, poly g, poly& q, poly& r) {
    assert(!g.empty() && g.back() && (&q != &r));
    if (f.size() < g.size()) {
        q = {0};
        r = move(f);
        return;
    }
    int n = f.size(), m = g.size(), k = n - m + 1;
    poly a(f.rbegin(), f.rbegin() + k), b(g.rbegin(), g.rend());
    b.resize(k);
    q = a * inv(b);
    q.resize(k);
    reverse(q.begin(), q.end());
    b = q * g;
    r.resize(m - 1);
    for (int i = 0; i < m - 1; i++)
        r[i] = f[i] - b[i];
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
        int k = max({m.a.size(), m.b.size(), m.c.size(), m.d.size()});
        if (k > 64 && min(a.size(), b.size()) > 64) {
            int len = k + max(a.size(), b.size()) - 1, n = 1;
            while (n < len)
                n <<= 1;
            array<poly, 4> f{m.a, m.b, m.c, m.d};
            for (poly& v : f) {
                v.resize(n);
                fft(v);
            }
            a.resize(n);
            b.resize(n);
            fft(a);
            fft(b);
            for (int i = 0; i < n; i++) {
                mint x = f[0][i] * a[i] + f[1][i] * b[i];
                b[i] = f[2][i] * a[i] + f[3][i] * b[i];
                a[i] = x;
            }
            ifft(a);
            ifft(b);
            a.resize(len);
            b.resize(len);
            trim(a);
            trim(b);
            return;
        }
        poly x = m.a * a + m.b * b, y = m.c * a + m.d * b;
        trim(x);
        trim(y);
        a = move(x);
        b = move(y);
    }

    static Mat mul(const Mat& x, const Mat& y) {
        int k = max({x.a.size(), x.b.size(), x.c.size(), x.d.size()});
        int l = max({y.a.size(), y.b.size(), y.c.size(), y.d.size()});
        if (min(k, l) > 64) {
            int len = k + l - 1, n = 1;
            while (n < len)
                n <<= 1;
            array<poly, 4> a{x.a, x.b, x.c, x.d}, b{y.a, y.b, y.c, y.d}, c;
            for (poly& v : a) {
                v.resize(n);
                fft(v);
            }
            for (poly& v : b) {
                v.resize(n);
                fft(v);
            }
            for (int i = 0; i < 4; i++) {
                c[i].resize(n);
                for (int j = 0; j < n; j++)
                    c[i][j] = a[i / 2 * 2][j] * b[i % 2][j] + a[i / 2 * 2 + 1][j] * b[i % 2 + 2][j];
                ifft(c[i]);
                c[i].resize(len);
                trim(c[i]);
            }
            return {move(c[0]), move(c[1]), move(c[2]), move(c[3])};
        }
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
// Half-GCD: O(n log^2 n). Work over a field; keep trailing zeroes.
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

// use init(n) before accessing fac / ifac / iv directly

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
        poly y(4 * o), z(2 * o), u(2 * o);
        for (int i = 0; i < m; i++)
            copy_n(x.begin() + i * n, n, y.begin() + 2 * i * n);
        y[2 * o] = 1;
        fft(y);
        for (int i = 0; i < 2 * o; i++)
            z[i] = y[2 * i] * y[2 * i + 1];
        ifft(z);
        z[0] -= 1;
        for (int i = 1; i < 2 * m; i++)
            copy_n(z.begin() + i * n, n / 2, z.begin() + i * (n / 2));
        z.resize(o);
        solve(z, f, 2 * m, n / 2, w);
        for (int i = 0; i < 2 * m; i++)
            copy_n(z.begin() + i * (n / 2), n / 2, u.begin() + i * n);
        fft(u);
        x.resize(4 * o);
        for (int i = 0; i < 2 * o; i++) {
            x[2 * i] = y[2 * i + 1] * u[i];
            x[2 * i + 1] = y[2 * i] * u[i];
        }
        ifft(x);
        for (int i = 0; i < m; i++)
            copy_n(x.begin() + 2 * (i + m) * n, n, x.begin() + i * n);
        x.resize(o);
    }
};

// f(g(x)) mod x^n; n defaults to f.size(). g[0] may be nonzero.
// O(k log^2 k), k=max(n,f.size()); at most 2^21 coefficients.
poly compose(poly f, const poly& g, int n = -1) {
    if (n < 0) n = f.size();
    assert(0 <= n && n <= (1 << 21));
    if (!n) return {};
    mint w = g.empty() ? mint(0) : g[0];
    if (!w && f.size() > (size_t)n) f.resize(n);
    assert(f.size() <= (1 << 21));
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
    assert(0 <= n && n <= (1 << 21));
    if (!n) return {};
    assert(f.empty() || !f[0]);
    if (n == 1) return {0};
    assert(f.size() > 1 && f[1]);
    if (n == 2) return {0, f[1].inv()};
    f.resize(n);
    int len = 1;
    while (len < n)
        len <<= 1;
    poly x(2 * len), y(2 * len), u(4 * len), v(4 * len), rt(2 * len);
    rt[0] = 1;
    for (int i = 1; i < 2 * len; i <<= 1) {
        mint w = mint(3).pow((MOD - 1) / (4 * i)).inv();
        for (int j = 0; j < i; j++)
            rt[i + j] = rt[j] * w;
    }
    mint w = f[1].inv(), p = -1, c = mint(2).inv();
    for (int i = 1; i < n; i++) {
        p *= w;
        x[i] = f[i] * p;
    }
    y[0] = 1;
    int j = 1;
    for (int i = n; i > 1; j <<= 1) {
        int o = (i + 1) / 2, m = 1;
        while (m < 4 * i * j)
            m <<= 1;
        u.assign(m, 0);
        v.assign(m, 0);
        for (int k = 0; k < j; k++) {
            copy_n(x.begin() + i * k, i, u.begin() + 2 * i * k);
            copy_n(y.begin() + i * k, i, v.begin() + 2 * i * k);
        }
        u[2 * i * j] = 1;
        fft(u);
        fft(v);
        x.resize(m / 2);
        y.resize(m / 2);
        for (int k = 0; k < m / 2; k++) {
            x[k] = u[2 * k] * u[2 * k + 1];
            mint a = u[2 * k + 1] * v[2 * k], b = u[2 * k] * v[2 * k + 1];
            y[k] = (i & 1) ? (a + b) * c : (a - b) * rt[k] * c;
        }
        ifft(x);
        ifft(y);
        if (4 * i * j == m) x[0] -= 1;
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
poly interp(vector<mint> x, vector<mint> y) {
    return PolyTree(move(x)).interp(y);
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

// end for polynomial/ntt-fast-full.cpp
/////////////////////////
// !!!!! Requires GNU C++17/20, AVX2 and <immintrin.h>.
// Contains mint already; do not paste another mint or poly. !!!!
// !!!!! Transforms need invertible factorials. !!!!
