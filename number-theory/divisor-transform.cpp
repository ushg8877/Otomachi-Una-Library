// 数论变换，下标为 1..n；a[0] 占位。T 支持加、减和乘法。
// DivisorTransform t(3); auto c=t.gcd_convolution(vector<int>{0,1,2,3}, {0,1,2,3});
// c[k]=sum_{gcd(i,j)=k} a[i]*b[j]；lcm_convolution 只返回下标不超过 n 的项。
// 筛表可复用，每次变换 O(n log log n)，空间 O(n)。
struct DivisorTransform {
    int n;
    vector<int> primes;

    explicit DivisorTransform(int n) : n(n) {
        assert(n >= 0 && n < INT_MAX);
        vector<bool> marked(n + 1);
        for (int p = 2; p <= n; ++p)
            if (!marked[p]) {
                primes.push_back(p);
                for (ll j = 1LL * p * p; j <= n; j += p)
                    marked[j] = true;
            }
    }

    // divisor_zeta(a) 变为每个下标的约数和；inverse=true 做莫比乌斯反演。
    template <class T>
    void divisor_zeta(vector<T>& a, bool inverse = false) const {
        assert(a.size() == size_t(n) + 1);
        for (int p : primes) {
            int end = n / p;
            if (inverse)
                for (int i = end; i; --i)
                    a[i * p] -= a[i];
            else
                for (int i = 1; i <= end; ++i)
                    a[i * p] += a[i];
        }
    }

    template <class T>
    void multiple_zeta(vector<T>& a, bool inverse = false) const {
        assert(a.size() == size_t(n) + 1);
        for (int p : primes) {
            int end = n / p;
            if (inverse)
                for (int i = 1; i <= end; ++i)
                    a[i] -= a[i * p];
            else
                for (int i = end; i; --i)
                    a[i] += a[i * p];
        }
    }

    template <class T>
    vector<T> gcd_convolution(vector<T> a, vector<T> b) const {
        multiple_zeta(a);
        multiple_zeta(b);
        a[0] = T{};
        for (int i = 1; i <= n; ++i)
            a[i] = a[i] * b[i];
        multiple_zeta(a, true);
        return a;
    }

    template <class T>
    vector<T> lcm_convolution(vector<T> a, vector<T> b) const {
        divisor_zeta(a);
        divisor_zeta(b);
        a[0] = T{};
        for (int i = 1; i <= n; ++i)
            a[i] = a[i] * b[i];
        divisor_zeta(a, true);
        return a;
    }
};
