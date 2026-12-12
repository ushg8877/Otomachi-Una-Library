////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/number-theory/linear-sieve.cpp
//
////////////////////////////////////////////////////////////////
// LinearSieve s(100); auto f=s.factorize(72); // {{2,3},{3,2}}
// 每个合数按最小质因子生成一次，时间和空间 O(n)。可同时持有多个范围的筛表。
struct LinearSieve {
    vector<char> is_prime;
    vector<int> prime, minp, phi, mu;
    int m = 0; // 兼容原模板，prime[1..m] 为质数表。

    LinearSieve() = default;

    explicit LinearSieve(int n) { init(n); }

    void init(int n) {
        assert(0 <= n && n < INT_MAX);
        is_prime.assign(n + 1, false);
        prime.assign(1, 0);
        minp.assign(n + 1, 0);
        phi.assign(n + 1, 0);
        mu.assign(n + 1, 0);
        if (n) phi[1] = mu[1] = 1;
        for (int i = 2; i <= n; ++i) {
            if (!minp[i]) {
                prime.push_back(i);
                is_prime[i] = true;
                minp[i] = i;
                phi[i] = i - 1;
                mu[i] = -1;
            }
            for (size_t j = 1; j < prime.size(); ++j) {
                int p = prime[j];
                ll x = 1LL * i * p;
                if (x > n) break;
                minp[x] = p;
                if (p == minp[i]) {
                    phi[x] = phi[i] * p;
                    break; // 含平方因子，mu[x]=0。
                }
                phi[x] = phi[i] * (p - 1);
                mu[x] = -mu[i];
            }
        }
        m = int(prime.size()) - 1;
    }

    vector<pair<int, int>> factorize(int x) const {
        assert(x > 0 && x < (int)minp.size());
        vector<pair<int, int>> powers;
        while (x > 1) {
            int p = minp[x], e = 0;
            do {
                x /= p;
                ++e;
            } while (minp[x] == p);
            powers.emplace_back(p, e);
        }
        return powers;
    }
};

// 与 Pollard-Rho、ModInt 同用时可定义 LINEAR_SIEVE_NO_GLOBALS，只保留类。
#ifndef LINEAR_SIEVE_NO_GLOBALS
LinearSieve sieve_table;
auto& is_prime = sieve_table.is_prime;
auto& prime = sieve_table.prime;
auto& minp = sieve_table.minp;
auto& phi = sieve_table.phi;
auto& mu = sieve_table.mu;
int& m = sieve_table.m;

void init(int n) {
    sieve_table.init(n);
}
#endif
// end for number-theory/linear-sieve.cpp
/////////////////////////
