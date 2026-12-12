// 扩展 Lucas，n、k 为无符号 64 位整数。例：CompositeBinomial cb(72); cb.C(10,4)==66。
// 正模数 m 分解为互质的质数幂 q。预处理 O(sqrt(m)+sum q) 时间、O(sum q) 空间，
// 查询 O(sum(log_p n+log q))。宜用于各 q 都较小的模数，如 2^10*3^8。
struct CompositeBinomial {
private:
    static ll inverse(ll a, ll m) {
        ll x = 1, y = 0;
        while (m) {
            ll d = a / m;
            a -= d * m;
            swap(a, m);
            x -= d * y;
            swap(x, y);
        }
        assert(a == 1);
        return x;
    }

    struct PrimePower {
        int p, q, e;
        ll weight;
        vector<int> prefix;

        PrimePower(int p, int q, int e, int m) : p(p), q(q), e(e), prefix(size_t(q) + 1, 1) {
            // CRT 的固定权：在本分量为 1，其余分量为 0。
            weight = (m / q) * (inverse(m / q, q) + q) % m;
            for (ll i = 1; i <= q; ++i)
                prefix[i] = i % p ? prefix[i - 1] * i % q : prefix[i - 1];
        }

        // 返回 n! 去掉所有因子 p 后的剩余类，以及 p 的指数。
        pair<ll, ull> factorial(ull n) const {
            ull count = 0;
            ll unit = 1;
            while (n) {
                // 整个剩余系的单位乘积为 ±1，其平方为 1。
                if ((n / q) & 1) unit = unit * prefix[q] % q;
                unit = unit * prefix[n % q] % q;
                n /= p;
                count += n;
            }
            return {unit, count};
        }

        ll choose(ull n, ull k) const {
            auto [a, x] = factorial(n);
            auto [b, y] = factorial(k);
            auto [c, z] = factorial(n - k);
            ull v = x - y - z;
            if (v >= unsigned(e)) return 0;
            ll res = a * (inverse(b * c % q, q) + q) % q;
            for (ull i = 0; i < v; ++i)
                res = res * p % q;
            return res;
        }
    };

    vector<PrimePower> parts;
    int mod;

public:
    explicit CompositeBinomial(int m) : mod(m) {
        assert(m > 0);
        for (int p = 2; p <= m / p; ++p)
            if (m % p == 0) {
                int q = 1, e = 0;
                do {
                    q *= p;
                    ++e;
                    m /= p;
                } while (m % p == 0);
                parts.emplace_back(p, q, e, mod);
            }
        if (m > 1) parts.emplace_back(m, m, 1, mod);
    }

    int C(ull n, ull k) const {
        if (k > n) return 0;
        ll ans = 0;
        for (const auto& t : parts)
            ans = (ans + t.weight * t.choose(n, k)) % mod;
        return int(ans);
    }
};
