// 区间筛，先建表至 floor(sqrt(max_r))，按块枚举 [l,r] 内的质数。
// SegmentedSieve s(1000000000000LL); s.visit(90,110,[](ll p){cout<<p<<'\n';});
// 也可直接 auto ps=s.primes(90,110)。visit 的额外空间为 O(block)。
// 每块计算起点需要遍历不超过 sqrt(r) 的质数，区间很长时宜调大 block。
struct SegmentedSieve {
    ll limit;
    vector<int> base;

    explicit SegmentedSieve(ll max_r) : limit(max_r) {
        assert(limit >= 0);
        ll n = sqrtl(limit);
        while (n && n > limit / n)
            --n;
        while (n + 1 <= limit / (n + 1))
            ++n;
        assert(n < INT_MAX);
        vector<bool> composite(n + 1);
        for (int p = 2; p <= n; ++p)
            if (!composite[p]) {
                base.push_back(p);
                for (ll i = 1LL * p * p; i <= n; i += p)
                    composite[i] = true;
            }
    }

    template <class Visit>
    void visit(ll l, ll r, Visit&& report, int block = 1 << 18) const {
        assert(r <= limit && block > 0);
        l = max(l, 2LL);
        vector<char> composite;
        while (l <= r) {
            int len = int(min<ll>(r - l + 1, block));
            ll hi = l + len - 1;
            composite.assign(len, 0);
            for (ll p : base) {
                if (p * p > hi) break;
                ll start = max(p * p - l, (p - l % p) % p);
                for (ll i = start; i < len; i += p)
                    composite[i] = 1;
            }
            for (int i = 0; i < len; ++i)
                if (!composite[i]) report(l + i);
            if (hi == r) break;
            l = hi + 1;
        }
    }

    vector<ll> primes(ll l, ll r) const {
        vector<ll> ans;
        visit(l, r, [&](ll p) { ans.push_back(p); });
        return ans;
    }
};
