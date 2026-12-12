////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/dynamic-mod-int.cpp
//
////////////////////////////////////////////////////////////////
// 不同 Id 使用各自的模数。例：using Z=DynamicModInt<1>; Z::setM(17); Z z=23;
// 默认别名 mint 使用 Id=0。只在修改本 Id 的模数时，才会使这一类型的旧值失效。
template <int Id = 0>
struct DynamicModInt {
    inline static unsigned M = 998244353;
    inline static unsigned long long NEG_INV_M = -1ULL / M;

    static void setM(unsigned m) {
        assert(1 < m && m <= INT_MAX);
        M = m;
        NEG_INV_M = -1ULL / M;
    }

    static unsigned mod() { return M; }

    unsigned x;

    unsigned val() const { return x; }

    // y must already be in [0,M); skips reduction.
    static DynamicModInt raw(unsigned y) {
        assert(y < M);
        DynamicModInt a;
        a.x = y;
        return a;
    }

    DynamicModInt() : x(0U) {}

    DynamicModInt(unsigned x_) : x(x_ % M) {}

    DynamicModInt(unsigned long long x_) : x(x_ % M) {}

    DynamicModInt(int x_) : x(((x_ %= static_cast<int>(M)) < 0) ? (x_ + static_cast<int>(M)) : x_) {}

    DynamicModInt(long long x_)
        : x(((x_ %= static_cast<long long>(M)) < 0) ? (x_ + static_cast<long long>(M)) : x_) {}

    DynamicModInt(long y) : DynamicModInt((long long)y) {}

    DynamicModInt(unsigned long y) : DynamicModInt((unsigned long long)y) {}

    DynamicModInt(__int128 y) : DynamicModInt((long long)(y % M)) {}

    DynamicModInt(__uint128_t y) : DynamicModInt((unsigned)(y % M)) {}

    DynamicModInt& operator+=(const DynamicModInt& a) {
        x += a.x;
        if (x >= M) x -= M;
        return *this;
    }

    DynamicModInt& operator-=(const DynamicModInt& a) {
        x -= a.x;
        if (x >= M) x += M;
        return *this;
    }

    DynamicModInt& operator*=(const DynamicModInt& a) {
        const unsigned long long y = static_cast<unsigned long long>(x) * a.x;
        const unsigned long long q =
            static_cast<unsigned long long>((static_cast<unsigned __int128>(NEG_INV_M) * y) >> 64);
        const unsigned long long r = y - M * q;
        x = r - M * (r >= M);
        return *this;
    }

    DynamicModInt& operator/=(const DynamicModInt& a) { return (*this *= a.inv()); }

    template <class I = long long>
    DynamicModInt pow(I exponent) const {
        static_assert(is_integral_v<I> && sizeof(I) <= 8);
        ull k = exponent;
        DynamicModInt base = *this, result = 1;
        if constexpr (is_signed_v<I>)
            if (exponent < 0) {
                base = base.inv();
                k = 0 - k;
            }
        while (k) {
            if (k & 1) result *= base;
            k >>= 1;
            if (k) base *= base;
        }
        return result;
    }

    optional<DynamicModInt> try_inv() const {
        unsigned a = M, b = x;
        ll y = 0, z = 1;
        while (b) {
            unsigned q = a / b;
            a -= q * b;
            swap(a, b);
            y -= q * z;
            swap(y, z);
        }
        if (a != 1) return nullopt;
        return raw(y < 0 ? y + M : y);
    }

    DynamicModInt inv() const {
        auto res = try_inv();
        assert(res);
        return *res;
    }

    DynamicModInt operator+() const { return *this; }

    DynamicModInt operator-() const {
        DynamicModInt a;
        a.x = x ? (M - x) : 0U;
        return a;
    }

    DynamicModInt& operator++() {
        if (++x == M) x = 0;
        return *this;
    }

    DynamicModInt& operator--() {
        if (!x) x = M;
        --x;
        return *this;
    }

    DynamicModInt operator++(int) {
        DynamicModInt a = *this;
        ++*this;
        return a;
    }

    DynamicModInt operator--(int) {
        DynamicModInt a = *this;
        --*this;
        return a;
    }

    bool operator!() const { return x == 0; }

    explicit operator bool() const { return x != 0; }

    friend bool operator==(const DynamicModInt& a, const DynamicModInt& b) { return a.x == b.x; }

    friend bool operator!=(const DynamicModInt& a, const DynamicModInt& b) { return a.x != b.x; }

    friend DynamicModInt operator+(DynamicModInt a, const DynamicModInt& b) { return a += b; }

    friend DynamicModInt operator-(DynamicModInt a, const DynamicModInt& b) { return a -= b; }

    friend DynamicModInt operator*(DynamicModInt a, const DynamicModInt& b) { return a *= b; }

    friend DynamicModInt operator/(DynamicModInt a, const DynamicModInt& b) { return a /= b; }

    friend istream& operator>>(istream& i, DynamicModInt& a) {
        ll x;
        if (i >> x) a = DynamicModInt(x);
        return i;
    }

    friend ostream& operator<<(ostream& o, const DynamicModInt& a) { return o << a.x; }
};

using mint = DynamicModInt<>;

vector<mint> fac, ifac, inv;
unsigned fact_mod = 0;

void init_fact(int n = 0) {
    assert(0 <= n && (unsigned)n < mint::M);
    if (fact_mod != mint::M) {
        fac = {1};
        ifac = {1};
        inv = {0};
    }
    int first = fac.size();
    if (n >= first) {
        fac.resize(n + 1);
        ifac.resize(n + 1);
        inv.resize(n + 1);
        for (int i = first; i <= n; ++i)
            fac[i] = fac[i - 1] * mint::raw(i);
        ifac[n] = fac[n].inv();
        for (int i = n; i >= first; --i) {
            inv[i] = ifac[i] * fac[i - 1];
            ifac[i - 1] = ifac[i] * mint::raw(i);
        }
    }
    fact_mod = mint::M;
}

inline mint C(int x, int y) {
    if (x < 0 || y < x) return 0;
    assert(fact_mod == mint::M && y < (int)fac.size());
    return fac[y] * ifac[x] * ifac[y - x];
}

inline mint binom(int y, int x) {
    return C(x, y);
}

// end for math/dynamic-mod-int.cpp
/////////////////////////
// !!!!! Call mint::setM before creating values; changing M invalidates
// them. !!!!
