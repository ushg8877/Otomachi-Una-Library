////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/big-int.cpp
//
////////////////////////////////////////////////////////////////
struct BigInt {
    static constexpr int base = 1000000000;
    vector<int> a;
    int sign = 1;

    BigInt(long long x = 0) {
        unsigned long long y = x;
        if (x < 0) sign = -1, y = 0 - y;
        for (; y; y /= base)
            a.push_back(y % base);
    }

    void trim() {
        while (!a.empty() && !a.back())
            a.pop_back();
        if (a.empty()) sign = 1;
    }

    explicit operator bool() const { return !a.empty(); }

    int cmp_abs(const BigInt& b) const {
        if (a.size() != b.a.size()) return a.size() < b.a.size() ? -1 : 1;
        for (int i = (int)a.size() - 1; i >= 0; i--)
            if (a[i] != b.a[i]) return a[i] < b.a[i] ? -1 : 1;
        return 0;
    }

    int cmp(const BigInt& b) const { return sign != b.sign ? (sign < b.sign ? -1 : 1) : sign * cmp_abs(b); }

    bool operator<(const BigInt& b) const { return cmp(b) < 0; }

    bool operator>(const BigInt& b) const { return cmp(b) > 0; }

    bool operator<=(const BigInt& b) const { return cmp(b) <= 0; }

    bool operator>=(const BigInt& b) const { return cmp(b) >= 0; }

    bool operator==(const BigInt& b) const { return sign == b.sign && a == b.a; }

    bool operator!=(const BigInt& b) const { return !(*this == b); }

    BigInt operator-() const {
        BigInt b = *this;
        if (b) b.sign = -b.sign;
        return b;
    }

    BigInt operator+() const { return *this; }

    // Add |b|*s, s=+1/-1; used by += and -= without temporary integers.
    BigInt& add(const BigInt& b, int s) {
        if (!b) return *this;
        if (!*this) {
            *this = b;
            sign = s;
            return *this;
        }
        int n = a.size(), m = b.a.size(), carry = 0;
        if (sign == s) {
            a.resize(max(n, m));
            for (int i = 0; i < m || (carry && i < n); i++) {
                int x = a[i] + (i < m ? b.a[i] : 0) + carry;
                carry = x >= base;
                a[i] = x - carry * base;
            }
            if (carry) a.push_back(carry);
            return *this;
        } else {
            int c = cmp_abs(b);
            if (!c) {
                a.clear();
                sign = 1;
                return *this;
            }
            a.resize(max(n, m));
            for (int i = 0; i < m || (carry && i < n); i++) {
                int x = a[i] - (i < m ? b.a[i] : 0);
                if (c < 0) x = -x;
                x -= carry;
                carry = x < 0;
                a[i] = x + (carry ? base : 0);
            }
            if (c < 0) sign = s;
        }
        trim();
        return *this;
    }

    BigInt operator+(const BigInt& b) const {
        BigInt c = *this;
        c += b;
        return c;
    }

    BigInt operator-(const BigInt& b) const {
        BigInt c = *this;
        c -= b;
        return c;
    }

    // Drop l low limbs, then multiply by x.
    BigInt mul(int x, int l = 0) const {
        assert(0 <= x && x < base && 0 <= l && l <= (int)a.size());
        if (!x || l == (int)a.size()) return 0;
        if (x == 1 && !l) return *this;
        BigInt c;
        c.sign = sign;
        c.a.resize(a.size() - l + 1);
        long long carry = 0;
        for (int i = l; i < (int)a.size(); i++) {
            long long y = 1ll * a[i] * x + carry;
            c.a[i - l] = y % base;
            carry = y / base;
        }
        c.a.back() = carry;
        c.trim();
        return c;
    }

    // DIF/DIT NTT; roots are cached independently for each modulus.
    template <int P>
    static int power(int a, int n) {
        int b = 1;
        for (; n; n >>= 1, a = 1ll * a * a % P)
            if (n & 1) b = 1ll * b * a % P;
        return b;
    }

    template <int P>
    static void ntt(vector<int>& a, bool inv) {
        int n = a.size();
        static vector<int> w{0, 1};
        for (int k = w.size(); k < n; k *= 2) {
            w.resize(k * 2);
            int z = power<P>(3, (P - 1) / (k * 2));
            for (int i = k / 2; i < k; i++) {
                w[i * 2] = w[i];
                w[i * 2 + 1] = 1ll * w[i] * z % P;
            }
        }
        if (!inv) {
            for (int k = n / 2; k; k /= 2)
                for (int i = 0; i < n; i += k * 2)
                    for (int j = 0; j < k; j++) {
                        int x = a[i + j], y = a[i + j + k];
                        a[i + j] = x + y >= P ? x + y - P : x + y;
                        a[i + j + k] = 1ll * (x >= y ? x - y : x - y + P) * w[k + j] % P;
                    }
        } else {
            for (int k = 1; k < n; k *= 2)
                for (int i = 0; i < n; i += k * 2)
                    for (int j = 0; j < k; j++) {
                        int x = a[i + j], y = 1ll * a[i + j + k] * w[k + j] % P;
                        a[i + j] = x + y >= P ? x + y - P : x + y;
                        a[i + j + k] = x >= y ? x - y : x - y + P;
                    }
            reverse(a.begin() + 1, a.end());
            int z = power<P>(n, P - 2);
            for (int& x : a)
                x = 1ll * x * z % P;
        }
    }

    template <int P>
    static vector<int> conv(const int* a, int n, const int* b, int m) {
        if (n < m) {
            swap(a, b);
            swap(n, m);
        }
        int step = n > 2 * m ? m : n, k = 1;
        while (k < 3 * (step + m) - 1)
            k *= 2;
        assert(k <= (1 << 25));
        vector<int> x(k), y(k), c(3 * (n + m) - 1);
        auto put = [](vector<int>& x, const int* a, int n) {
            fill(x.begin(), x.end(), 0);
            for (int i = 0; i < n; i++) {
                x[i * 3] = a[i] % 1000;
                x[i * 3 + 1] = a[i] / 1000 % 1000;
                x[i * 3 + 2] = a[i] / 1000000;
            }
        };
        put(y, b, m);
        ntt<P>(y, false);
        for (int l = 0; l < n; l += step) {
            int len = min(step, n - l);
            if (a == b && n == m)
                x = y;
            else {
                put(x, a + l, len);
                ntt<P>(x, false);
            }
            for (int i = 0; i < k; i++)
                x[i] = 1ll * x[i] * y[i] % P;
            ntt<P>(x, true);
            for (int i = 0; i < 3 * (len + m) - 1; i++) {
                int& v = c[l * 3 + i];
                v += x[i];
                if (v >= P) v -= P;
            }
        }
        return c;
    }

    static void mul_ntt(const int* a, int n, const int* b, int m, int* c) {
        const int P = 167772161, Q = 469762049;
        static const int inv = power<Q>(P, Q - 2);
        auto x = conv<P>(a, n, b, m), y = conv<Q>(a, n, b, m);
        long long carry = 0;
        int v = 0, p = 1;
        for (int i = 0; i < 3 * (n + m); i++) {
            if (i < (int)x.size()) {
                int t = 1ll * (y[i] - x[i] + Q) * inv % Q;
                carry += x[i] + 1ll * P * t;
            }
            v += (carry % 1000) * p;
            carry /= 1000;
            p *= 1000;
            if (i % 3 == 2) c[i / 3] = v, v = 0, p = 1;
        }
        assert(!carry);
    }

    BigInt operator*(const BigInt& b) const {
        BigInt c;
        if (!*this || !b) return c;
        c.sign = sign * b.sign;
        c.a.resize(a.size() + b.a.size());
        int l = 0, r = 0;
        while (!a[l])
            l++;
        while (!b.a[r])
            r++;
        int n = a.size() - l, m = b.a.size() - r;
        const int *x = a.data() + l, *y = b.a.data() + r;
        int* z = c.a.data() + l + r;
        // 单个有效数位时按位带进位，避免逐列求和及反复储存中间结果。
        if (n == 1 || m == 1) {
            if (n < m) {
                swap(x, y);
                swap(n, m);
            }
            ll carry = 0;
            for (int i = 0; i < n; ++i) {
                ll value = 1LL * x[i] * y[0] + carry;
                z[i] = value % base;
                carry = value / base;
            }
            z[n] = carry;
            c.trim();
            return c;
        }
        // At most 16 products per column; their sum fits in ull.
        if (min(n, m) > 128) {
            mul_ntt(x, n, y, m, z);
        } else if (3 <= min(n, m) && min(n, m) <= 16) {
            unsigned long long carry = 0;
            for (int k = 0; k < n + m - 1; k++) {
                for (int i = max(0, k - m + 1); i <= min(k, n - 1); i++)
                    carry += 1ull * x[i] * y[k - i];
                z[k] = carry % base;
                carry /= base;
            }
            z[n + m - 1] = carry;
        } else
            for (int i = 0; i < n; i++) {
                long long carry = 0;
                for (int j = 0; j < m; j++) {
                    long long v = z[i + j] + 1ll * x[i] * y[j] + carry;
                    z[i + j] = v % base;
                    carry = v / base;
                }
                z[i + m] = carry;
            }
        c.trim();
        return c;
    }

    // 整数幂，约定 0^0=1。例：BigInt(2).pow(100)。
    BigInt pow(ull k) const {
        BigInt result = 1, base_value = *this;
        while (k) {
            if (k & 1) result *= base_value;
            k >>= 1;
            if (k) base_value *= base_value;
        }
        return result;
    }

    // Shift by whole base-1e9 limbs, truncating towards zero.
    BigInt shift(int k) const {
        BigInt b;
        if (k >= 0) {
            if (!*this) return b;
            b.a.resize(a.size() + k);
            copy(a.begin(), a.end(), b.a.begin() + k);
        } else if ((size_t)(-(long long)k) < a.size())
            b.a.assign(a.begin() - k, a.end());
        if (b) b.sign = sign;
        return b;
    }

    // floor(base^(2*n)/a), a>0 and a.a.back()>=base/2.
    static BigInt reciprocal(const BigInt& a) {
        assert(a && a.sign == 1 && a.a.back() >= base / 2);
        int n = a.a.size();
        BigInt p = BigInt(1).shift(2 * n);
        if (n <= 64) return p.divmod(a, false).first;
        int k = (n - 1) / 2;
        BigInt x = reciprocal(a.shift(-k));
        BigInt q = x.mul(2).shift(k) - (x * x * a).shift(-2 * (n - k));
        BigInt r = p - q * a;
        while (r.sign < 0) {
            q -= 1;
            r += a;
        }
        while (r >= a) {
            q += 1;
            r -= a;
        }
        return q;
    }

    // Positive normalized operands; reuse one reciprocal for all blocks.
    static pair<BigInt, BigInt> div_fast(const BigInt& a, const BigInt& b) {
        int m = b.a.size(), n = a.a.size();
        assert(a >= b && b.sign == 1);
        if (n < 2 * m - 2) {
            int k = 2 * m - n - 2;
            BigInt q = div_fast(a.shift(-k), b.shift(-k)).first;
            BigInt r = a - q * b;
            while (r.sign < 0) {
                q -= 1;
                r += b;
            }
            return {move(q), move(r)};
        }
        BigInt inv = reciprocal(b), q, r;
        q.a.resize(n - m + 1);
        for (int i = (n - 1) / m * m; i >= 0; i -= m) {
            BigInt x;
            x.a.resize(r.a.size() + m);
            copy(r.a.begin(), r.a.end(), x.a.begin() + m);
            copy_n(a.a.begin() + i, min(m, n - i), x.a.begin());
            x.trim();
            BigInt t = (x * inv).shift(-2 * m);
            r = x - t * b;
            while (r >= b) {
                t += 1;
                r -= b;
            }
            assert(r.sign == 1 && (!t || i + t.a.size() <= q.a.size()));
            if (t) copy(t.a.begin(), t.a.end(), q.a.begin() + i);
        }
        q.trim();
        return {move(q), move(r)};
    }

    // Division truncates towards zero; remainder has the dividend's sign.
    // Set rem=false when only the quotient is needed.
    pair<BigInt, BigInt> divmod(const BigInt& b, bool rem = true) const {
        assert(b);
        if (cmp_abs(b) < 0) return {0, rem ? *this : BigInt()};
        BigInt q, r;
        q.sign = sign * b.sign;
        // Drop the divisor's zero low limbs; restore the low part in r.
        int k = 0;
        while (!b.a[k])
            k++;
        int n = a.size() - k, m = b.a.size() - k;
        if (m == 1) {
            q.a.resize(n);
            long long carry = 0;
            for (int i = n - 1; i >= 0; i--) {
                long long x = carry * base + a[i + k];
                q.a[i] = x / b.a[k];
                carry = x % b.a[k];
            }
            q.trim();
            if (rem) {
                r.sign = sign;
                r.a.resize(k + (carry != 0));
                copy_n(a.begin(), k, r.a.begin());
                if (carry) r.a[k] = carry;
                r.trim();
            }
            return {move(q), move(r)};
        }
        int norm = base / (b.a.back() + 1);
        BigInt x = mul(norm, k), y = b.mul(norm, k);
        if (m > 128 && n - m > 128 && 1ll * m * (n - m) > 2000000) {
            x.sign = y.sign = 1;
            auto z = div_fast(x, y);
            q = move(z.first);
            q.sign = sign * b.sign;
            q.trim();
            if (rem) {
                r = z.second.divmod(BigInt(norm), false).first;
                r.a.insert(r.a.begin(), a.begin(), a.begin() + k);
                r.sign = sign;
                r.trim();
            }
            return {move(q), move(r)};
        }
        x.a.resize(n + 1);
        q.a.resize(n - m + 1);
        for (int i = n - m; i >= 0; i--) {
            long long v = 1ll * x.a[i + m] * base + x.a[i + m - 1];
            long long d = min(v / y.a[m - 1], (long long)base - 1);
            long long t = v - d * y.a[m - 1];
            while (t < base && d * y.a[m - 2] > t * base + x.a[i + m - 2]) {
                d--;
                t += y.a[m - 1];
            }
            long long carry = 0;
            for (int j = 0; j < m; j++) {
                long long z = d * y.a[j] + carry;
                int v = x.a[i + j] - z % base;
                x.a[i + j] = v + (v < 0 ? base : 0);
                carry = z / base + (v < 0);
            }
            x.a[i + m] -= carry;
            if (x.a[i + m] < 0) {
                d--;
                int carry = 0;
                for (int j = 0; j < m; j++) {
                    int v = x.a[i + j] + y.a[j] + carry;
                    carry = v >= base;
                    x.a[i + j] = v - carry * base;
                }
                x.a[i + m] += carry;
            }
            q.a[i] = d;
        }
        q.trim();
        if (rem) {
            r.sign = sign;
            r.a.resize(m + k);
            long long carry = 0;
            copy_n(a.begin(), k, r.a.begin());
            for (int i = m - 1; i >= 0; i--) {
                long long v = carry * base + x.a[i];
                r.a[i + k] = v / norm;
                carry = v % norm;
            }
            r.trim();
        }
        return {move(q), move(r)};
    }

    // Division truncates toward zero; divisor must be nonzero.
    BigInt operator/(const BigInt& b) const { return divmod(b, false).first; }

    BigInt operator%(const BigInt& b) const { return divmod(b).second; }

    BigInt& operator+=(const BigInt& b) { return add(b, b.sign); }

    BigInt& operator-=(const BigInt& b) { return add(b, -b.sign); }

    BigInt& operator*=(const BigInt& b) { return *this = *this * b; }

    BigInt& operator/=(const BigInt& b) { return *this = *this / b; }

    BigInt& operator%=(const BigInt& b) { return *this = *this % b; }

    static bool parse(const string& s, BigInt& x) {
        if (s.empty()) return false;
        int l = (s[0] == '+' || s[0] == '-');
        if (l == (int)s.size()) return false;
        BigInt y;
        y.sign = s[0] == '-' ? -1 : 1;
        y.a.reserve((s.size() - l + 8) / 9);
        for (int r = s.size(); r > l; r -= 9) {
            int v = 0;
            for (int i = max(l, r - 9); i < r; i++) {
                if (s[i] < '0' || s[i] > '9') return false;
                v = v * 10 + s[i] - '0';
            }
            y.a.push_back(v);
        }
        y.trim();
        x = move(y);
        return true;
    }

    friend istream& operator>>(istream& in, BigInt& x) {
        string s;
        if (in >> s && !parse(s, x)) in.setstate(ios::failbit);
        return in;
    }

    string str() const {
        if (!*this) return "0";
        string s;
        if (sign < 0) s += '-';
        if (a.size() > 2) s.reserve(s.size() + 9 * a.size());
        s += to_string(a.back());
        for (int i = (int)a.size() - 2; i >= 0; i--) {
            string t = to_string(a[i]);
            s.append(9 - t.size(), '0');
            s += t;
        }
        return s;
    }

    friend ostream& operator<<(ostream& out, const BigInt& x) { return out << x.str(); }
};

// Half-GCD with a Lehmer base case. Internal transformation matrices.
struct BigInt_GCD {
    using Mat = array<BigInt, 4>;

    static Mat unit() { return {1, 0, 0, 1}; }

    static void apply(Mat& t, BigInt& a, BigInt& b) {
        BigInt x = t[0] * a + t[1] * b, y = t[2] * a + t[3] * b;
        a = move(x);
        b = move(y);
        if (a.sign < 0) {
            a.sign = 1;
            t[0] = -t[0];
            t[1] = -t[1];
        }
        if (b.sign < 0) {
            b.sign = 1;
            t[2] = -t[2];
            t[3] = -t[3];
        }
        if (a < b) {
            swap(a, b);
            swap(t[0], t[2]);
            swap(t[1], t[3]);
        }
    }

    static Mat mul(const Mat& a, const Mat& b) {
        return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2],
                a[2] * b[1] + a[3] * b[3]};
    }

    static void step(BigInt& a, BigInt& b, Mat& t) {
        auto [q, r] = a.divmod(b);
        a = move(b);
        b = move(r);
        BigInt x = t[0] - q * t[2], y = t[1] - q * t[3];
        t[0] = move(t[2]);
        t[1] = move(t[3]);
        t[2] = move(x);
        t[3] = move(y);
    }

    // Batch quotients whose lower and upper estimates agree.
    static bool lehmer(BigInt& a, BigInt& b, Mat& t) {
        int n = a.a.size(), m = b.a.size();
        if (n < 2 || m + 1 < n) return false;
        const int B = BigInt::base;
        long long x = 1ll * a.a[n - 1] * B + a.a[n - 2];
        long long y = m == n ? 1ll * b.a[n - 1] * B + b.a[n - 2] : b.a.back();
        long long u = 1, v = 0, w = 0, z = 1;
        while (y + w > 0 && y + z > 0 && x + u >= 0 && x + v >= 0) {
            long long q = (x + u) / (y + w);
            if (!q || q != (x + v) / (y + z)) break;
            __int128 s = (__int128)u - q * (__int128)w;
            __int128 r = (__int128)v - q * (__int128)z;
            if (s <= -B || s >= B || r <= -B || r >= B) break;
            long long h = x - q * y;
            x = y;
            y = h;
            u = w;
            v = z;
            w = s;
            z = r;
        }
        if (!v) return false;
        Mat r{u, v, w, z};
        apply(r, a, b);
        t = mul(r, t);
        return true;
    }

    static Mat half(BigInt& a, BigInt& b) {
        int n = a.a.size(), m = n / 2;
        Mat t = unit();
        if ((int)b.a.size() <= m) return t;
        if (n <= 64) {
            while ((int)b.a.size() > m)
                if (!lehmer(a, b, t)) step(a, b, t);
            return t;
        }
        BigInt x = a.shift(-m), y = b.shift(-m);
        t = half(x, y);
        apply(t, a, b);
        if ((int)b.a.size() <= m) return t;
        step(a, b, t);
        if ((int)b.a.size() <= m) return t;
        int k = max(0, 2 * m - (int)a.a.size());
        x = a.shift(-k);
        y = b.shift(-k);
        Mat r = half(x, y);
        apply(r, a, b);
        return mul(r, t);
    }
};

// Nonnegative gcd; gcd(0,0)=0. Arguments may be moved to avoid copies.
BigInt gcd(BigInt a, BigInt b) {
    a.sign = b.sign = 1;
    if (a < b) swap(a, b);
    while (b) {
        if (a.a.size() <= 2) {
            auto value = [](const BigInt& a) {
                long long x = 0;
                for (int i = (int)a.a.size() - 1; i >= 0; i--)
                    x = x * BigInt::base + a.a[i];
                return x;
            };
            return BigInt(std::gcd(value(a), value(b)));
        }
        if (a.a.size() > 64)
            BigInt_GCD::half(a, b);
        else {
            auto t = BigInt_GCD::unit();
            if (BigInt_GCD::lehmer(a, b, t)) continue;
        }
        if (b) {
            a %= b;
            swap(a, b);
        }
    }
    return a;
}

// end for math/big-int.cpp
/////////////////////////
// !!!!! NTT length must not exceed 2^25; large unbalanced products split. !!!!
