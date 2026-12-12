////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fenwick/sum.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = ll>
struct Sum_BIT {
private:
    int first = 1, last = 0, n = 0;
    vector<type> a;

public:
    void set() {
        first = 1;
        last = n = 0;
        a.clear();
    }

    void setRange(int l, int r) {
        ll m = (ll)r - l + 1;
        assert(0 <= m && m < INT_MAX - 1);
        first = l;
        last = r;
        n = m;
        a.assign(n + 2, type());
    }

    void setN(int n) { setRange(1, n); }

    // Initialize a[i]=f(i) on [l,r], O(n).
    template <class F>
    void setRange(int l, int r, F f) {
        setRange(l, r);
        for (int i = 1; i <= n; i++) {
            a[i] += f((int)((ll)first + i - 1));
            ll j = (ll)i + (i & -i);
            if (j <= n) a[j] += a[i];
        }
    }

    template <class F>
    void setN(int n, F f) {
        setRange(1, n, move(f));
    }

    // Point add; last+1 is allowed as a difference-array sentinel.
    void add(ll x, const type& v) {
        assert(!a.empty() && first <= x && x <= (ll)last + 1);
        for (ll i = x - first + 1; i <= n + 1; i += i & -i)
            a[i] += v;
    }

    type ask(ll x) const {
        assert((ll)first - 1 <= x && x <= last);
        type ans = type();
        for (int i = x - first + 1; i; i -= i & -i)
            ans += a[i];
        return ans;
    }

    type ask(int l, int r) const {
        assert(first <= l && (ll)l <= 1ll + r && r <= last);
        if (l > r) return type();
        int x = r - first + 1, y = l - first;
        type right{}, left{};
        while (x > y) {
            right += a[x];
            x -= x & -x;
        }
        while (y > x) {
            left += a[y];
            y -= y & -y;
        }
        return right - left;
    }

    // First position whose nonempty prefix satisfies a monotone predicate.
    // Return last+1 on failure. Example: lower_bound([&](ll s){return s>=k;});
    template <class Pred>
    ll lower_bound(Pred&& reached) const {
        int k = 0;
        type sum{};
        for (int step = n ? 1 << __lg(n) : 0; step; step >>= 1) {
            int j = k + step;
            if (j > n) continue;
            type next = sum;
            next += a[j];
            if (!reached(next)) {
                sum = move(next);
                k = j;
            }
        }
        return (ll)first + k;
    }
};

// end for data-structure/fenwick/sum.cpp
/////////////////////////
