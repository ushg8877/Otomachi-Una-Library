////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fenwick/fenwick.cpp
//
////////////////////////////////////////////////////////////////
// info() is identity; += must be associative and commutative.
template <typename info = ll>
struct BIT {
private:
    int first = 1, last = 0, n = 0;
    vector<info> a;

    info query(int x) const {
        info ans = info();
        for (; x; x -= x & -x)
            ans += a[x];
        return ans;
    }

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
        a.assign(n + 2, info());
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

    void add(ll x, const info& v) {
        assert(!a.empty() && first <= x && x <= (ll)last + 1);
        for (ll i = x - first + 1; i <= n + 1; i += i & -i)
            a[i] += v;
    }

    // Prefix aggregate; ask(first-1) returns identity. O(log n).
    info ask(ll x) const {
        assert((ll)first - 1 <= x && x <= last);
        return query(x - first + 1);
    }

    // Range aggregate; requires subtraction only when called. O(log n).
    info ask(int l, int r) const {
        assert(first <= l && (ll)l <= 1ll + r && r <= last);
        if (l > r) return info();
        int x = r - first + 1, y = l - first;
        info right{}, left{};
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
        info sum{};
        for (int step = n ? 1 << __lg(n) : 0; step; step >>= 1) {
            int j = k + step;
            if (j > n) continue;
            info next = sum;
            next += a[j];
            if (!reached(next)) {
                sum = move(next);
                k = j;
            }
        }
        return (ll)first + k;
    }
};

// Range add / range sum: setRange(l,r), add(l,r,v), ask(l,r).
template <typename type = ll>
struct rars {
    int vl = 1, vr = 0;
    BIT<type> T0, T1;

    void set() {
        vl = 1;
        vr = 0;
        T0.set();
        T1.set();
    }

    void setRange(int l, int r) {
        vl = l;
        vr = r;
        T0.setRange(l, r);
        T1.setRange(l, r);
    }

    void setN(int n) { setRange(1, n); }

    // Add x to [l,r]; the difference-array sentinel is handled internally.
    void add(int l, int r, const type& x) {
        assert(vl <= l && (ll)l <= 1ll + r && r <= vr);
        if (l > r) return;
        ll a = (ll)l - vl + 1, b = (ll)r - vl + 2;
        T0.add(l, x);
        T0.add((ll)r + 1, -x);
        T1.add(l, x * a);
        T1.add((ll)r + 1, -(x * b));
    }

    type query(ll x) const { return T0.ask(x) * (x - vl + 2) - T1.ask(x); }

    type ask(int l, int r) const {
        assert(vl <= l && (ll)l <= 1ll + r && r <= vr);
        return l <= r ? query(r) - query((ll)l - 1) : type();
    }
};

// end for data-structure/fenwick/fenwick.cpp
/////////////////////////
