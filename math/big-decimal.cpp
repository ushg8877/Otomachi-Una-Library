////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/big-decimal.cpp
//
////////////////////////////////////////////////////////////////
template <int N = 50>
struct BigDecimal {
    static_assert(N >= 0);
    BigInt x; // Actual value is x/10^N.

    BigDecimal(long long a = 0) : x(shift(BigInt(a), N)) {}

    // Multiply by 10^n; negative n truncates toward zero.
    static BigInt shift(BigInt a, int n) {
        assert(n != INT_MIN);
        if (!a || !n) return a;
        int k = abs(n) / 9, p = 1;
        for (int i = abs(n) % 9; i--; p *= 10)
            ;
        if (n >= 0) {
            a.a.reserve(a.a.size() + k + 1);
            if (p != 1) {
                long long carry = 0;
                for (int& x : a.a) {
                    long long v = 1ll * x * p + carry;
                    x = v % BigInt::base;
                    carry = v / BigInt::base;
                }
                if (carry) a.a.push_back(carry);
            }
            a.a.insert(a.a.begin(), k, 0);
        } else {
            if (k >= (int)a.a.size()) return BigInt();
            a.a.erase(a.a.begin(), a.a.begin() + k);
            if (p == 1) return a;
            long long r = 0;
            for (int i = (int)a.a.size() - 1; i >= 0; i--) {
                long long v = r * BigInt::base + a.a[i];
                a.a[i] = v / p;
                r = v % p;
            }
            a.trim();
        }
        return a;
    }

    static BigDecimal make(BigInt a) {
        BigDecimal b;
        b.x = move(a);
        return b;
    }

    explicit operator bool() const { return (bool)x; }

    BigDecimal operator+() const { return *this; }

    BigDecimal operator-() const { return make(-x); }

    friend BigDecimal operator+(BigDecimal a, const BigDecimal& b) {
        a += b;
        return a;
    }

    friend BigDecimal operator-(BigDecimal a, const BigDecimal& b) {
        a -= b;
        return a;
    }

    friend BigDecimal operator*(const BigDecimal& a, const BigDecimal& b) {
        return make(shift(a.x * b.x, -N));
    }

    friend BigDecimal operator/(const BigDecimal& a, const BigDecimal& b) {
        assert(b);
        return make(shift(a.x, N) / b.x);
    }

    BigDecimal& operator+=(const BigDecimal& b) {
        x += b.x;
        return *this;
    }

    BigDecimal& operator-=(const BigDecimal& b) {
        x -= b.x;
        return *this;
    }

    BigDecimal& operator*=(const BigDecimal& b) { return *this = *this * b; }

    BigDecimal& operator/=(const BigDecimal& b) { return *this = *this / b; }

    friend bool operator==(const BigDecimal& a, const BigDecimal& b) { return a.x == b.x; }

    friend bool operator!=(const BigDecimal& a, const BigDecimal& b) { return !(a == b); }

    friend bool operator<(const BigDecimal& a, const BigDecimal& b) { return a.x < b.x; }

    friend bool operator>(const BigDecimal& a, const BigDecimal& b) { return b < a; }

    friend bool operator<=(const BigDecimal& a, const BigDecimal& b) { return !(b < a); }

    friend bool operator>=(const BigDecimal& a, const BigDecimal& b) { return !(a < b); }

    // Read ordinary decimal notation (also .5, 1.); no scientific notation.
    friend istream& operator>>(istream& in, BigDecimal& a) {
        string s, t;
        if (!(in >> s)) return in;
        int l = (s[0] == '+' || s[0] == '-'), k = 0;
        bool dot = false, digit = false;
        for (int i = l; i < (int)s.size(); i++) {
            char c = s[i];
            if (c == '.' && !dot) {
                dot = true;
                continue;
            }
            if (c < '0' || c > '9') {
                in.setstate(ios::failbit);
                return in;
            }
            digit = true;
            if (!dot || k < N) {
                t += c;
                if (dot) k++;
            }
        }
        if (!digit) {
            in.setstate(ios::failbit);
            return in;
        }
        t.append(N - k, '0');
        if (t.empty()) t = "0";
        if (s[0] == '-') t.insert(t.begin(), '-');
        if (!BigInt::parse(t, a.x)) in.setstate(ios::failbit);
        return in;
    }

    // Exactly n decimal places, truncated; independent of stream precision.
    string str(int n = N) const {
        assert(0 <= n && n <= N);
        BigInt a = shift(x, n - N);
        bool neg = a.sign < 0;
        a.sign = 1;
        string s = a.str();
        if (s.size() <= (size_t)n) s.insert(0, n + 1 - s.size(), '0');
        if (n) s.insert(s.size() - n, 1, '.');
        if (neg) s.insert(s.begin(), '-');
        return s;
    }

    // 显式调整保留位数，降低精度时向零截断。例：BigDecimal<3>(1).rescale<8>()。
    template <int M>
    BigDecimal<M> rescale() const {
        static_assert(M >= 0);
        return BigDecimal<M>::make(shift(x, M - N));
    }

    // Omit trailing fractional zeros; use str(n) for fixed-width decimals.
    friend ostream& operator<<(ostream& o, const BigDecimal& a) {
        string s = a.str();
        if (N) {
            while (s.back() == '0')
                s.pop_back();
            if (s.back() == '.') s.pop_back();
        }
        return o << s;
    }
};

// end for math/big-decimal.cpp
/////////////////////////
// !!!!! Paste math/big-int.cpp first. !!!!
// !!!!! Input, multiplication and division truncate to N decimal places. !!!!
