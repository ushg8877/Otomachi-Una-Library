// 先粘贴 math/mod-int.cpp。Comb<ModInt<10007>> cb；cb.C(n,k) 表示 n 选 k。
// Mint 的模数 p 必须是质数；常规阶乘、C、P 的上界 n<p，H 要求 n+k-1<p。
// 首次或扩容均摊 O(n)，已预处理的 C/P/H 为 O(1)。Lucas 按 p 进制拆位，适合小质数。
template <class Mint = mint>
struct Comb {
    vector<Mint> fac{1}, ifac{1};
    unsigned saved_mod = Mint::mod();

    void init(int n) {
        // 如使用动态模数，切换后清空旧阶乘表。
        if (saved_mod != Mint::mod()) {
            saved_mod = Mint::mod();
            fac = {1};
            ifac = {1};
        }
        int p = int(saved_mod), old = int(fac.size());
        assert(0 <= n && n < p);
        if (n < old) return;
        int end = int(min<long long>(p - 1, max<long long>(n, 2LL * old)));
        fac.resize(end + 1);
        ifac.resize(end + 1);
        for (int i = old; i <= end; ++i)
            fac[i] = fac[i - 1] * i;
        ifac[end] = fac[end].inv();
        for (int i = end; i > old; --i)
            ifac[i - 1] = ifac[i] * i;
    }

    Mint C(int n, int k) {
        if (k < 0 || k > n) return 0;
        init(n);
        return fac[n] * ifac[k] * ifac[n - k];
    }

    // k 很小而 n 很大时只预处理到 k。要求 k<p，时间 O(k)。
    Mint C_small_k(ull n, int k) {
        if (k < 0 || (ull)k > n) return 0;
        init(k);
        Mint ans = ifac[k];
        for (int i = 0; i < k; ++i)
            ans *= Mint(n - i);
        return ans;
    }

    // 多项式系数 (sum a_i)! / prod a_i!。
    Mint multinomial(const vector<int>& counts) {
        ll total = 0;
        for (int count : counts) {
            if (count < 0) return 0;
            total += count;
        }
        assert(total < Mint::mod());
        init(int(total));
        Mint ans = fac[total];
        for (int count : counts)
            ans *= ifac[count];
        return ans;
    }

    Mint P(int n, int k) {
        if (k < 0 || k > n) return 0;
        init(n);
        return fac[n] * ifac[n - k];
    }

    // 从 n 类中可重复地选 k 个，不计顺序。
    Mint H(int n, int k) {
        if (n < 0 || k < 0) return 0;
        if (!n) return k == 0 ? 1 : 0;
        assert((long long)n + k - 1 < Mint::mod());
        return C(int((long long)n + k - 1), k);
    }

    Mint Lucas(unsigned long long n, unsigned long long k) {
        unsigned p = Mint::mod();
        Mint ans = 1;
        while (k) {
            int a = n % p, b = k % p;
            if (b > a) return 0;
            // 大质数模下避免为 C(10^9,2) 分配整张阶乘表。
            int take = min(b, a - b);
            if (a >= 1000000 && take < a / 16)
                ans *= C_small_k(a, take);
            else
                ans *= C(a, b);
            n /= p;
            k /= p;
        }
        return ans;
    }

    // 半长为 n 的 Dyck 路条数 C(2n,n)-C(2n,n+1)。
    Mint Catalan(int n) {
        assert(n >= 0);
        return Lucas(2ULL * n, n) - Lucas(2ULL * n, (unsigned long long)n + 1);
    }

    // Stirling1 返回无符号第一类（恰好 k 个循环），Stirling2 为第二类（k 个非空集合）。
    // 时间 O(nk)，空间 O(k)。有符号第一类再乘 (-1)^(n-k)。
    static Mint stirling(int n, int k, bool first) {
        if (k < 0 || k > n) return 0;
        vector<Mint> dp(k + 1);
        dp[0] = 1;
        for (int i = 1; i <= n; ++i) {
            for (int j = min(i, k); j >= 1; --j)
                dp[j] = dp[j - 1] + dp[j] * (first ? i - 1 : j);
            dp[0] = 0;
        }
        return dp[k];
    }

    static Mint Stirling1(int n, int k) { return stirling(n, k, true); }

    static Mint Stirling2(int n, int k) { return stirling(n, k, false); }
};

// !!!!! cb.C(n,k) 采用先 n 后 k 的顺序，旧全局 C(k,n) 采用先 k 后 n 的顺序。 !!!!
