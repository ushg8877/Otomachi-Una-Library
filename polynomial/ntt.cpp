////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/ntt.cpp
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

// NTT roots and butterfly ratios.
constexpr unsigned MO = 998244353U;
constexpr unsigned MO2 = 2U * MO;
constexpr int FFT_MAX = 23;
constexpr array<mint, FFT_MAX + 1> FFT_ROOTS = {
    1U,         998244352U, 911660635U, 372528824U, 929031873U, 452798380U, 922799308U, 781712469U,
    476477967U, 166035806U, 258648936U, 584193783U, 63912897U,  350007156U, 666702199U, 968855178U,
    629671588U, 24514907U,  996173970U, 363395222U, 565042129U, 733596141U, 267099868U, 15311432U};
constexpr array<mint, FFT_MAX + 1> INV_FFT_ROOTS = {
    1U,         998244352U, 86583718U,  509520358U, 337190230U, 87557064U,  609441965U, 135236158U,
    304459705U, 685443576U, 381598368U, 335559352U, 129292727U, 358024708U, 814576206U, 708402881U,
    283043518U, 3707709U,   121392023U, 704923114U, 950391366U, 428961804U, 382752275U, 469870224U};
constexpr array<mint, FFT_MAX> FFT_RATIOS = {
    911660635U, 509520358U, 369330050U, 332049552U, 983190778U, 123842337U, 238493703U, 975955924U,
    603855026U, 856644456U, 131300601U, 842657263U, 730768835U, 942482514U, 806263778U, 151565301U,
    510815449U, 503497456U, 743006876U, 741047443U, 56250497U,  867605899U};
constexpr array<mint, FFT_MAX> INV_FFT_RATIOS = {
    86583718U,  372528824U, 373294451U, 645684063U, 112220581U, 692852209U, 155456985U, 797128860U,
    90816748U,  860285882U, 927414960U, 354738543U, 109331171U, 293255632U, 535113200U, 308540755U,
    121186627U, 608385704U, 438932459U, 359477183U, 824071951U, 103369235U};

// as[rev(i)] <- \sum_j \zeta^(ij) as[j]
void fft(mint* as, int n) {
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
        mint prod = 1U;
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
            mint prod = 1U;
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
            mint prod = 1U;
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
void ifft(mint* as, int n) {
    assert(!(n & (n - 1)));
    assert(1 <= n);
    assert(n <= 1 << FFT_MAX);
    int m = 1;
    if (m < n >> 1) {
        mint prod = 1U;
        for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
            for (int i = i0; i < i0 + m; ++i) {
                // < 2 MO
                const unsigned long long y = as[i].x + MO - as[i + m].x;
                as[i].x += as[i + m].x;          // < 2 MO
                as[i + m].x = (prod.x * y) % MO; // < MO
            }
            prod *= INV_FFT_RATIOS[__builtin_ctz(++h)];
        }
        m <<= 1;
    }
    for (; m < n >> 1; m <<= 1) {
        mint prod = 1U;
        for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
            for (int i = i0; i < i0 + (m >> 1); ++i) {
                // < 4 MO
                const unsigned long long y = as[i].x + MO2 - as[i + m].x;
                as[i].x += as[i + m].x; // < 4 MO
                // < 2 MO
                as[i].x = (as[i].x >= MO2) ? (as[i].x - MO2) : as[i].x;
                as[i + m].x = (prod.x * y) % MO; // < MO
            }
            for (int i = i0 + (m >> 1); i < i0 + m; ++i) {
                // < 2 MO
                const unsigned long long y = as[i].x + MO - as[i + m].x;
                as[i].x += as[i + m].x;          // < 2 MO
                as[i + m].x = (prod.x * y) % MO; // < MO
            }
            prod *= INV_FFT_RATIOS[__builtin_ctz(++h)];
        }
    }
    if (m < n) {
        for (int i = 0; i < m; ++i) {
            const unsigned y = as[i].x + MO2 - as[i + m].x; // < 4 MO
            as[i].x += as[i + m].x;                         // < 4 MO
            as[i + m].x = y;                                // < 4 MO
        }
    }
    const mint invN = mint(n).inv();
    for (int i = 0; i < n; ++i) {
        as[i] *= invN;
    }
}

void fft(poly& as) {
    fft(as.data(), as.size());
}

void ifft(poly& as) {
    ifft(as.data(), as.size());
}

// ----------------------------------------------------------------

poly operator*(poly f, poly g) {
    if (f.empty() || g.empty()) return {};
    assert(f.size() + g.size() - 1 <= (1 << FFT_MAX));
    if (min(f.size(), g.size()) <= 32) {
        poly h(f.size() + g.size() - 1);
        for (int i = 0; i < (int)f.size(); i++)
            for (int j = 0; j < (int)g.size(); j++)
                h[i + j] += f[i] * g[j];
        return h;
    }
    int n = f.size() + g.size();
    int l = 0;
    while ((1 << l) < n - 1)
        ++l;
    f.resize(1 << l);
    g.resize(1 << l);
    fft(f);
    fft(g);
    for (int i = 0; i < (1 << l); i++)
        f[i] *= g[i];
    ifft(f);
    f.resize(n - 1);
    return f;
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

// Formal inverse; only compute the new upper half each round.
poly inv(poly f) {
    assert(!f.empty() && f[0] && f.size() <= (1 << FFT_MAX));
    int n = f.size();
    poly g{f[0].inv()}, a, b;
    for (int m = 1; m < n; m <<= 1) {
        int t = m << 1;
        a.assign(f.begin(), f.begin() + min(n, t));
        a.resize(t);
        b = g;
        b.resize(t);
        fft(a);
        fft(b);
        for (int i = 0; i < t; i++)
            a[i] *= b[i];
        ifft(a);
        fill(a.begin(), a.begin() + m, 0);
        fft(a);
        for (int i = 0; i < t; i++)
            a[i] *= b[i];
        ifft(a);
        g.resize(min(n, t));
        for (int i = m; i < (int)g.size(); i++)
            g[i] = -a[i];
    }
    return g;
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
    assert(!f.empty() && f[0].x == 1);
    int n = f.size();
    poly g = diff(f) * inv(f);
    g.resize(n - 1);
    return integ(move(g));
}

// Formal exponential; f[0]=0. Integration denominators must be invertible.
poly exp(poly f) {
    assert(!f.empty() && !f[0]);
    int n = f.size();
    poly g{1};
    // exp(f)=g*(1+f-ln(g)) modulo x^(2*m).
    for (int m = 1; m < n; m <<= 1) {
        int t = min(n, m << 1);
        g.resize(t);
        poly h = ln(g), a(t - m);
        for (int i = m; i < t; i++)
            a[i - m] = f[i] - h[i];
        g.resize(m);
        a = g * a;
        g.resize(t);
        for (int i = m; i < t; i++)
            g[i] = a[i - m];
    }
    return g;
}

// f[0]=1; choose the square root with constant term 1.
poly sqrt(poly f) {
    assert(!f.empty() && f[0].x == 1);
    int n = f.size();
    poly g{1};
    mint v = mint(2).inv();
    for (int m = 1; m < n; m <<= 1) {
        int t = min(n, m << 1);
        g.resize(t);
        poly h = poly(f.begin(), f.begin() + t) * inv(g);
        for (int i = m; i < t; i++)
            g[i] = h[i] * v;
    }
    return g;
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
// end for polynomial/ntt.cpp
/////////////////////////
// !!!!! Contains mint already; do not paste another mint or poly
// implementation. !!!!
