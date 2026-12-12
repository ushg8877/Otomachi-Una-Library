////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/montgomery.cpp
//
////////////////////////////////////////////////////////////////
// 各 Id 具有独立的 Montgomery 参数。例：using Z=MontgomeryInt<1>; Z::setM(11);
template <int Id = 0>
struct MontgomeryInt {
    static unsigned getR(unsigned m) {
        unsigned r = m;
        for (int i = 0; i < 4; i++)
            r *= 2 - m * r;
        return -r;
    }

    inline static unsigned M = 998244353, R = getR(M), N2 = -ull(M) % M;

    // Set an odd modulus, 1<M<2^31; old values become invalid.
    static void setM(unsigned m) {
        assert(1 < m && m < (1u << 31) && (m & 1));
        M = m;
        R = getR(M);
        N2 = -ull(M) % M;
    }

    static unsigned mod() { return M; }

    // Return y/2^32 (mod M); requires y<M*2^32.
    static unsigned reduce(ull y) {
        unsigned z = (y + ull(unsigned(y) * R) * M) >> 32;
        return z >= M ? z - M : z;
    }

    unsigned x = 0;
    MontgomeryInt() = default;

    template <typename T>
    MontgomeryInt(T y) {
        unsigned z;
        if constexpr (is_signed_v<T>) {
            ll a = y % (ll)M;
            z = a < 0 ? a + M : a;
        } else
            z = y % (ull)M;
        x = reduce((ull)z * N2);
    }

    // x is in MontgomeryInt form; val() returns the ordinary residue.
    unsigned val() const { return reduce(x); }

    static MontgomeryInt raw(unsigned y) {
        assert(y < M);
        MontgomeryInt a;
        a.x = reduce((ull)y * N2);
        return a;
    }

    MontgomeryInt& operator+=(MontgomeryInt a) {
        if ((x += a.x) >= M) x -= M;
        return *this;
    }

    MontgomeryInt& operator-=(MontgomeryInt a) {
        if ((x -= a.x) >= M) x += M;
        return *this;
    }

    MontgomeryInt& operator*=(MontgomeryInt a) {
        x = reduce((ull)x * a.x);
        return *this;
    }

    MontgomeryInt& operator/=(MontgomeryInt a) { return *this *= a.inv(); }

    friend MontgomeryInt operator+(MontgomeryInt a, MontgomeryInt b) { return a += b; }

    friend MontgomeryInt operator-(MontgomeryInt a, MontgomeryInt b) { return a -= b; }

    friend MontgomeryInt operator*(MontgomeryInt a, MontgomeryInt b) { return a *= b; }

    friend MontgomeryInt operator/(MontgomeryInt a, MontgomeryInt b) { return a /= b; }

    optional<MontgomeryInt> try_inv() const {
        ll a = M, b = val(), y = 0, z = 1;
        while (b) {
            ll q = a / b;
            a -= q * b;
            swap(a, b);
            y -= q * z;
            swap(y, z);
        }
        if (a != 1) return nullopt;
        return raw(y < 0 ? y + M : y);
    }

    MontgomeryInt inv() const {
        auto res = try_inv();
        assert(res);
        return *res;
    }

    template <class I = long long>
    MontgomeryInt pow(I exponent) const {
        static_assert(is_integral_v<I> && sizeof(I) <= 8);
        ull k = exponent;
        MontgomeryInt base = *this, result = 1;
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

    MontgomeryInt operator+() const { return *this; }

    MontgomeryInt operator-() const {
        MontgomeryInt a;
        a.x = x ? M - x : 0;
        return a;
    }

    MontgomeryInt& operator++() { return *this += 1; }

    MontgomeryInt& operator--() { return *this -= 1; }

    MontgomeryInt operator++(int) {
        MontgomeryInt a = *this;
        ++*this;
        return a;
    }

    MontgomeryInt operator--(int) {
        MontgomeryInt a = *this;
        --*this;
        return a;
    }

    friend bool operator==(MontgomeryInt a, MontgomeryInt b) { return a.x == b.x; }

    friend bool operator!=(MontgomeryInt a, MontgomeryInt b) { return a.x != b.x; }

    explicit operator bool() const { return x != 0; }

    bool operator!() const { return !x; }

    friend istream& operator>>(istream& o, MontgomeryInt& a) {
        ll x;
        if (o >> x) a = x;
        return o;
    }

    friend ostream& operator<<(ostream& o, MontgomeryInt a) { return o << a.val(); }
};

using Montgomery = MontgomeryInt<>;
using mint = Montgomery;
// end for math/montgomery.cpp
/////////////////////////
// !!!!! M must be odd and 1<M<2^31; setM invalidates old values.
// Use val(), not x; division requires an invertible divisor. !!!!
