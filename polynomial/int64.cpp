////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/int64.cpp
//
////////////////////////////////////////////////////////////////
struct poly : vector<ull> {
    using vector<ull>::vector;
    using vector<ull>::operator=;
    poly() = default;

    poly(const vector<ull>& f) : vector<ull>(f) {}

    poly(vector<ull>&& f) noexcept : vector<ull>(move(f)) {}

    bool operator==(const poly& g) const { return size() == g.size() && equal(begin(), end(), g.begin()); }

    bool operator!=(const poly& g) const { return !(*this == g); }

    // Return f(x), O(size()); an empty polynomial is zero.
    ull operator()(ull x) const {
        ull ans = 0;
        for (int i = (int)size() - 1; i >= 0; i--)
            ans = ans * x + (*this)[i];
        return ans;
    }
};

using Poly = poly;

template <unsigned MOD>
struct Conv64 {
    using V = vector<unsigned>;

    static unsigned power(unsigned x, unsigned k) {
        unsigned ans = 1;
        for (; k; k >>= 1, x = 1ull * x * x % MOD)
            if (k & 1) ans = 1ull * ans * x % MOD;
        return ans;
    }

    struct NTT {
        static constexpr int FFT_MAX = 23;
        static constexpr unsigned MOD2 = MOD * 2;
        V FFT_RATIOS, INV_FFT_RATIOS;

        NTT() : FFT_RATIOS(FFT_MAX, 1), INV_FFT_RATIOS(FFT_MAX, 1) {
            static_assert(MOD < (1u << 30) && ((MOD - 1) % (1 << FFT_MAX) == 0));
            V root(FFT_MAX + 1), iroot(FFT_MAX + 1);
            root[FFT_MAX] = power(3, (MOD - 1) >> FFT_MAX);
            iroot[FFT_MAX] = power(root[FFT_MAX], MOD - 2);
            for (int i = FFT_MAX; i; i--)
                root[i - 1] = 1ull * root[i] * root[i] % MOD, iroot[i - 1] = 1ull * iroot[i] * iroot[i] % MOD;
            unsigned x = 1, y = 1;
            for (int i = 0; i < FFT_MAX - 1; i++) {
                FFT_RATIOS[i] = 1ull * root[i + 2] * x % MOD;
                INV_FFT_RATIOS[i] = 1ull * iroot[i + 2] * y % MOD;
                x = 1ull * x * iroot[i + 2] % MOD;
                y = 1ull * y * root[i + 2] % MOD;
            }
        }

        // as[rev(i)] <- \sum_j \zeta^(ij) as[j]
        void fft(unsigned* as, int n) const {
            assert(!(n & (n - 1)));
            assert(1 <= n);
            assert(n <= 1 << FFT_MAX);
            int m = n;
            if (m >>= 1) {
                for (int i = 0; i < m; ++i) {
                    const unsigned x = as[i + m];
                    as[i + m] = as[i] + MOD - x;
                    as[i] += x;
                }
            }
            if (m >>= 1) {
                unsigned prod = 1U;
                for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                    for (int i = i0; i < i0 + m; ++i) {
                        const unsigned x = (1ull * prod * as[i + m]) % MOD;
                        as[i + m] = as[i] + MOD - x;
                        as[i] += x;
                    }
                    prod = 1ull * prod * FFT_RATIOS[__builtin_ctz(++h)] % MOD;
                }
            }
            for (; m;) {
                if (m >>= 1) {
                    unsigned prod = 1U;
                    for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                        for (int i = i0; i < i0 + m; ++i) {
                            const unsigned x = (1ull * prod * as[i + m]) % MOD;
                            as[i + m] = as[i] + MOD - x;
                            as[i] += x;
                        }
                        prod = 1ull * prod * FFT_RATIOS[__builtin_ctz(++h)] % MOD;
                    }
                }
                if (m >>= 1) {
                    unsigned prod = 1U;
                    for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                        for (int i = i0; i < i0 + m; ++i) {
                            const unsigned x = (1ull * prod * as[i + m]) % MOD;
                            as[i] = (as[i] >= MOD2) ? (as[i] - MOD2) : as[i];
                            as[i + m] = as[i] + MOD - x;
                            as[i] += x;
                        }
                        prod = 1ull * prod * FFT_RATIOS[__builtin_ctz(++h)] % MOD;
                    }
                }
            }
            for (int i = 0; i < n; ++i) {
                as[i] = (as[i] >= MOD2) ? (as[i] - MOD2) : as[i];
                as[i] = (as[i] >= MOD) ? (as[i] - MOD) : as[i];
            }
        }

        // as[i] <- (1/n) \sum_j \zeta^(-ij) as[rev(j)]
        void ifft(unsigned* as, int n) const {
            assert(!(n & (n - 1)));
            assert(1 <= n);
            assert(n <= 1 << FFT_MAX);
            int m = 1;
            if (m < n >> 1) {
                unsigned prod = 1U;
                for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                    for (int i = i0; i < i0 + m; ++i) {
                        const unsigned long long y = as[i] + MOD - as[i + m];
                        as[i] += as[i + m];
                        as[i + m] = (prod * y) % MOD;
                    }
                    prod = 1ull * prod * INV_FFT_RATIOS[__builtin_ctz(++h)] % MOD;
                }
                m <<= 1;
            }
            for (; m < n >> 1; m <<= 1) {
                unsigned prod = 1U;
                for (int h = 0, i0 = 0; i0 < n; i0 += (m << 1)) {
                    for (int i = i0; i < i0 + (m >> 1); ++i) {
                        const unsigned long long y = as[i] + MOD2 - as[i + m];
                        as[i] += as[i + m];
                        as[i] = (as[i] >= MOD2) ? (as[i] - MOD2) : as[i];
                        as[i + m] = (prod * y) % MOD;
                    }
                    for (int i = i0 + (m >> 1); i < i0 + m; ++i) {
                        const unsigned long long y = as[i] + MOD - as[i + m];
                        as[i] += as[i + m];
                        as[i + m] = (prod * y) % MOD;
                    }
                    prod = 1ull * prod * INV_FFT_RATIOS[__builtin_ctz(++h)] % MOD;
                }
            }
            if (m < n) {
                for (int i = 0; i < m; ++i) {
                    const unsigned y = as[i] + MOD2 - as[i + m];
                    as[i] += as[i + m];
                    as[i + m] = y;
                }
            }
            const unsigned invN = power(n, MOD - 2);
            for (int i = 0; i < n; ++i) {
                as[i] = 1ull * as[i] * invN % MOD;
            }
        }
    };

    // Four 16-bit limbs; each integer coefficient is less than 2^56.
    static vector<V> mul(const poly& f, const poly& g, int n) {
        static const NTT ntt;
        auto transform = [&](const poly& f) {
            vector<V> a(4);
            for (int k = 0; k < 4; ++k) {
                a[k].resize(n);
                for (size_t i = 0; i < f.size(); ++i)
                    a[k][i] = (f[i] >> (16 * k)) & 65535;
                ntt.fft(a[k].data(), n);
            }
            return a;
        };
        auto a = transform(f);
        vector<V> second, c(4);
        if (&f != &g) second = transform(g);
        const auto& b = (&f == &g ? a : second);
        V h(n);
        for (int k = 0; k < 4; k++) {
            for (int i = 0; i < n; i++) {
                ull x = 0;
                for (int j = 0; j <= k; j++)
                    x += 1ull * a[j][i] * b[k - j][i];
                h[i] = x % MOD;
            }
            ntt.ifft(h.data(), n);
            c[k].assign(h.begin(), h.begin() + f.size() + g.size() - 1);
        }
        return c;
    }
};

// Odd numbers are exactly the invertible elements modulo 2^64.
ull inv64(ull x) {
    assert(x & 1);
    ull y = 1;
    for (int i = 0; i < 6; i++)
        y *= 2 - x * y;
    return y;
}

// O(n log n); unsigned overflow is intentional throughout this template.
poly operator*(const poly& f, const poly& g) {
    if (f.empty() || g.empty()) return {};
    assert(f.size() + g.size() - 1 <= (1 << 23));
    int m = f.size() + g.size() - 1;
    poly h(m);
    if (min(f.size(), g.size()) <= 32) {
        for (int i = 0; i < (int)f.size(); i++)
            for (int j = 0; j < (int)g.size(); j++)
                h[i + j] += f[i] * g[j];
        return h;
    }
    int n = 1;
    while (n < m)
        n <<= 1;
    constexpr unsigned p = 998244353, q = 469762049;
    static const unsigned v = Conv64<q>::power(p % q, q - 2);
    auto a = Conv64<p>::mul(f, g, n), b = Conv64<q>::mul(f, g, n);
    for (int k = 0; k < 4; k++)
        for (int i = 0; i < m; i++) {
            ull x = 1ull * (b[k][i] + q - a[k][i] % q) * v % q;
            h[i] += (x * p + a[k][i]) << (16 * k);
        }
    return h;
}

// Return [x^k] f/g; g[0] must be odd. O(d log(d+1) log(k+1)).
ull coef(poly numerator, poly denominator, ll k) {
    assert(k >= 0 && !denominator.empty() && (denominator[0] & 1));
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
    return numerator.empty() ? ull(0) : numerator[0] * inv64(denominator[0]);
}

// a has d initial terms; a[n]=sum c[j]*a[n-1-j], 0-based k.
ull kth(const poly& a, const poly& c, ll k) {
    assert(k >= 0 && a.size() == c.size());
    if (k < (ll)a.size()) return a[k];
    if (a.empty()) return 0;
    poly g(c.size() + 1);
    g[0] = 1;
    for (int i = 0; i < (int)c.size(); i++)
        g[i + 1] = 0 - c[i];
    poly f = a * g;
    f.resize(a.size());
    return coef(move(f), move(g), k);
}

// Solve for an order-d recurrence over Z/(2^64), including even pivots.
// Internal helper; O(a.size()*d^2) time, O(a.size()*d) space.
bool rec64(const poly& a, int d, poly& c) {
    int n = a.size() - d, r = 0;
    vector<poly> b(n, poly(d + 1));
    vector<int> p(d);
    iota(p.begin(), p.end(), 0);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < d; j++)
            b[i][j] = a[i + d - 1 - j];
        b[i][d] = a[i + d];
    }
    for (; r < min(n, d); r++) {
        int x = -1, y = -1, v = 64;
        for (int i = r; i < n; i++)
            for (int j = r; j < d; j++)
                if (b[i][j]) {
                    int t = __builtin_ctzll(b[i][j]);
                    if (t < v) x = i, y = j, v = t;
                }
        if (x < 0) break;
        swap(b[x], b[r]);
        swap(p[y], p[r]);
        for (poly& row : b)
            swap(row[y], row[r]);
        ull z = inv64(b[r][r] >> v);
        for (int j = r; j <= d; j++)
            b[r][j] *= z;
        for (int i = r + 1; i < n; i++) {
            ull t = b[i][r] >> v;
            for (int j = r; j <= d; j++)
                b[i][j] -= t * b[r][j];
        }
    }
    for (int i = r; i < n; i++)
        if (b[i][d]) return false;
    poly x(d);
    for (int i = r - 1; i >= 0; i--) {
        ull z = b[i][d];
        for (int j = i + 1; j < d; j++)
            z -= b[i][j] * x[j];
        if (z & (b[i][i] - 1)) return false;
        x[i] = z >> __builtin_ctzll(b[i][i]);
    }
    c.resize(d);
    for (int i = 0; i < d; i++)
        c[p[i]] = x[i];
    return true;
}

// Infer a shortest recurrence; provide >=2*d samples of an order-d sequence.
// Ring elimination costs O(n^3 log(n+1)); prefer kth(a,c,k) if c is known.
ull kth(const poly& a, ll k) {
    assert(k >= 0);
    if (k < (ll)a.size()) return a[k];
    if (a.empty()) return 0;
    int l = 0, r = a.size() / 2;
    poly c;
    bool ok = rec64(a, r, c);
    assert(ok);
    while (l < r) {
        int m = (l + r) >> 1;
        if (rec64(a, m, c))
            r = m;
        else
            l = m + 1;
    }
    ok = rec64(a, l, c);
    assert(ok);
    return kth(poly(a.begin(), a.begin() + l), c, k);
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

// end for polynomial/int64.cpp
/////////////////////////
// !!!!! ull arithmetic wraps modulo 2^64. coef requires odd g[0].
// Do not combine with another poly implementation. !!!!
