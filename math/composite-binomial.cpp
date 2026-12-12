// 扩展 Lucas。例：ExLucas cb(72); cb.C(23, 7) == 69。n、k 为无符号 64 位整数。
// 把正 int 模数 m 分解为互质的质数幂 q = p^e，分别计算后用 CRT 合并。
// 全部建表时预处理 O(sqrt(m) + sum q)，空间 O(sum q)，查询 O(sum(log_p n + log q))。
// q > table_limit 时跳过该表，每层另需 O(1 + min(k, n-k, q)) 时间，适合 k 较小的情形。
struct CompositeBinomial {
private:
    static ll inverse(ll a, ll mod) {
        ll m = mod, x = 1, y = 0;
        while (m) {
            ll d = a / m;
            a -= d * m;
            swap(a, m);
            x -= d * y;
            swap(x, y);
        }
        assert(a == 1);
        return x < 0 ? x + mod : x;
    }

    struct PrimePower {
        int p, q, e;
        ll weight;
        vector<int> prefix;

        PrimePower(int prime, int power, int exponent, int m, int table_limit)
            : p(prime), q(power), e(exponent) {
            // CRT 的固定权：在本分量为 1，其余分量为 0。
            weight = (m / q) * inverse(m / q, q) % m;
            if (q > table_limit) return;
            prefix.resize(q);
            prefix[0] = 1;
            for (ll i = 1; i < q; ++i)
                prefix[i] = i % p ? prefix[i - 1] * i % q : prefix[i - 1];
        }

        // (l,r] 中跳过 p 的倍数。每 q 个数为一块，互逆的数两两抵消。
        // 若 q 是 8 的倍数，整块乘积为 1，其他情形为 -1。
        ll product(ull l, ull r) const {
            ull len = r - l;
            bool negative = ((len / q) & 1) && !(p == 2 && e >= 3);
            ll ans = negative ? q - 1 : 1;
            int tail = len % q;
            if (tail == 0) return ans;
            if (l == 0 && !prefix.empty()) return ans * prefix[tail] % q;
            for (int i = 0; i < tail; ++i) {
                ll x = (r - i) % q;
                if (x % p) ans = ans * x % q;
            }
            return ans;
        }

        ll choose(ull n, ull k) const {
            ull r = n - k;
            // Legendre 公式。先算组合数中 p 的指数，足够大时无需计算单位部分。
            int v = 0;
            for (ull a = n, b = k, c = r; b || a != c;) {
                a /= p;
                b /= p;
                c /= p;
                v += int(a - b - c);
                if (v >= e) return 0;
            }

            ll num = 1, den = 1;
            while (k || n != r) {
                // 无表时先约去 r!，只需遍历 (r,n] 与 (0,k] 的尾块。
                if (prefix.empty()) {
                    num = num * product(r, n) % q;
                } else {
                    num = num * product(0, n) % q;
                    den = den * product(0, r) % q;
                }
                den = den * product(0, k) % q;

                // 剩下的 p 的倍数各除去一个 p，便得到下一层的三个阶乘。
                n /= p;
                k /= p;
                r /= p;
            }
            ll res = num * inverse(den, q) % q;
            for (int i = 0; i < v; ++i)
                res = res * p % q;
            return res;
        }
    };

    vector<PrimePower> parts;
    int mod;

public:
    explicit CompositeBinomial(int m, int table_limit = 2'000'000) : mod(m) {
        assert(m > 0 && table_limit >= 0);
        for (int p = 2; p <= m / p; ++p)
            if (m % p == 0) {
                int q = 1, e = 0;
                do {
                    q *= p;
                    ++e;
                    m /= p;
                } while (m % p == 0);
                parts.emplace_back(p, q, e, mod, table_limit);
            }
        if (m > 1) parts.emplace_back(m, m, 1, mod, table_limit);
    }

    int C(ull n, ull k) const {
        if (mod == 1 || k > n) return 0;
        k = min(k, n - k);
        if (!k) return 1;
        ll ans = 0;
        for (const auto& t : parts)
            ans = (ans + t.weight * t.choose(n, k)) % mod;
        return int(ans);
    }
};

using ExLucas = CompositeBinomial;

// 单次查询不建表。固定模数多次询问时复用 ExLucas cb(m)。
inline int exlucas(ull n, ull k, int m) {
    return ExLucas(m, 0).C(n, k);
}
