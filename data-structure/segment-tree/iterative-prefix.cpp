////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/iterative-prefix.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = ll>
struct zkw_segt {
    //////////////////////////////////////////////////////////////
    // information
    struct info {
        // sum and maximum prefix sum, including the empty prefix
        type s, mx;

        info() : s(), mx() {}

        info(const type& _s, const type& _mx) : s(_s), mx(_mx) {}

        inline info& operator+=(const info& y) {
            type os = s;
            s += y.s;
            type t = os + y.mx;
            mx = max(mx, t);
            return *this;
        }

        inline info operator+(const info& y) const {
            info ans = *this;
            ans += y;
            return ans;
        }
    };

    /////////////////////////////////////////////////////////////////
    // basic segment tree template, private operations
private:
    int n = 0, base = 0;
    vector<info> a;

    void modify(int x, info v) {
        x += base + 1;
        a[x] = v;
        while (x > 1)
            x >>= 1, a[x] = a[x << 1] + a[x << 1 | 1];
    }

    info query(int l, int r) const {
        l += base, r += base + 2;
        info prefix, suffix;
        // 两个哨兵成为兄弟时，中间已没有待合并的块。
        while ((l ^ r) != 1) {
            if (!(l & 1)) prefix = prefix + a[l ^ 1];
            if (r & 1) suffix = a[r ^ 1] + suffix;
            l >>= 1, r >>= 1;
        }
        return prefix + suffix;
    }

    /////////////////////////////////////////////////////////////////
    // basic segment tree template, public operations
public:
    void setN(int _n) {
        assert(1 <= _n && _n < (1 << 29));
        n = _n;
        base = 1;
        while (base < n + 2)
            base *= 2;
        a.assign(size_t(2) * base, info());
    }

    // Bulk initialization over [0,n), O(n).
    template <class Leaf>
    void setN(int count, Leaf&& leaf) {
        setN(count);
        for (int i = 0; i < n; i++) {
            type x = leaf(i);
            a[base + 1 + i] = info(x, max(type{}, x));
        }
        for (int i = base - 1; i > 0; --i)
            a[i] = a[2 * i] + a[2 * i + 1];
    }

    // Assign a scalar leaf; its maximum prefix includes the empty prefix.
    void upd(int x, const type& a) { upd(x, a, max(type(), a)); }

    // Assign complete leaf information {sum,maximum prefix}.
    void upd(int x, const type& a, const type& b) {
        assert(0 <= x && x < n);
        modify(x, info(a, b));
    }

    type ask(int l, int r) const {
        assert(0 <= l && l <= r && r < n);
        return query(l, r).mx;
    }

    // Largest valid r in [l,r]; return {r,info}, empty r=l-1. O(log n).
    // f(empty) must be true; extension may only change true to false.
    template <class F>
    pair<ll, info> max_right(ll l, F f) const {
        assert(0 <= l && l <= n);
        info s;
        bool ok = f(s);
        assert(ok);
        (void)ok;
        if (l == n) return {l - 1, s};
        int p = l + base + 1;
        do {
            while (!(p & 1))
                p >>= 1;
            info next = s + a[p];
            if (!f(next)) {
                while (p < base) {
                    p <<= 1;
                    info t = s + a[p];
                    if (f(t)) {
                        s = t;
                        p++;
                    }
                }
                return {p - base - 2, s};
            }
            s = move(next);
            p++;
        } while ((p & -p) != p);
        return {n - 1, s};
    }

    // Smallest valid l in [l,r]; return {l,info}, empty l=r+1.
    // Same predicate requirements; the information keeps left-to-right order.
    template <class F>
    pair<ll, info> min_left(ll r, F f) const {
        assert(-1 <= r && r < n);
        info s;
        bool ok = f(s);
        assert(ok);
        (void)ok;
        if (r == -1) return {0, s};
        int p = r + base + 2;
        do {
            p--;
            while (p > 1 && (p & 1))
                p >>= 1;
            info next = a[p] + s;
            if (!f(next)) {
                while (p < base) {
                    p = p << 1 | 1;
                    info t = a[p] + s;
                    if (f(t)) {
                        s = t;
                        p--;
                    }
                }
                return {p - base, s};
            }
            s = move(next);
        } while ((p & -p) != p);
        return {0, s};
    }
};

// end for data-structure/segment-tree/iterative-prefix.cpp
/////////////////////////
// !!!!! Search predicates must be monotone and accept empty info. !!!!
