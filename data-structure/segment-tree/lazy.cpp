////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/lazy.cpp
//
////////////////////////////////////////////////////////////////
// info() is the empty identity; a+b merges adjacent intervals.
// info+=lazt applies a tag; old+=new composes in time order.
// lazt() is identity, with empty()/set() to test/reset it.
template <typename info, typename lazt>
struct segt {
private:
    int first = 1, last = 0;
    vector<info> tree;
    vector<lazt> pending;

    inline void push(int id, const lazt& x, int len) {
        tree[id] += x;
        if (len > 1) pending[id] += x;
    }

    inline void pushdown(int id, int l, int r) {
        // 下传时必须先执行孩子已有的标记，再执行当前节点的标记。
        if (pending[id].empty()) return;
        int mid = l + (r - l) / 2;
        push(id << 1, pending[id], mid - l + 1);
        push(id << 1 | 1, pending[id], r - mid);
        pending[id].set();
    }

    inline void pushup(int id) { tree[id] = tree[id << 1] + tree[id << 1 | 1]; }

    template <class F>
    void build(int id, int l, int r, F& f) {
        if (l == r) {
            tree[id] = f(l);
            return;
        }
        int mid = l + (r - l) / 2;
        build(id << 1, l, mid, f);
        build(id << 1 | 1, mid + 1, r, f);
        pushup(id);
    }

    template <class F>
    void modify(int x, F& f, int id, int l, int r) {
        if (l == r) {
            f(tree[id]);
            return;
        }
        int mid = l + (r - l) / 2;
        pushdown(id, l, r);
        if (x <= mid)
            modify(x, f, id << 1, l, mid);
        else
            modify(x, f, id << 1 | 1, mid + 1, r);
        pushup(id);
    }

    void modify(int query_left, int query_right, const lazt& v, int id, int l, int r) {
        if (query_left <= l && r <= query_right) {
            push(id, v, r - l + 1);
            return;
        }
        int mid = l + (r - l) / 2;
        pushdown(id, l, r);
        if (query_left <= mid) modify(query_left, query_right, v, id << 1, l, mid);
        if (mid < query_right) modify(query_left, query_right, v, id << 1 | 1, mid + 1, r);
        pushup(id);
    }

    info query(int query_left, int query_right, int id, int l, int r) {
        if (query_left <= l && r <= query_right) return tree[id];
        int mid = l + (r - l) / 2;
        pushdown(id, l, r);
        if (query_right <= mid) return query(query_left, query_right, id << 1, l, mid);
        if (mid < query_left) return query(query_left, query_right, id << 1 | 1, mid + 1, r);
        return query(query_left, query_right, id << 1, l, mid) +
               query(query_left, query_right, id << 1 | 1, mid + 1, r);
    }

    int find_first(info x, int id, int l, int r) {
        if (l == r) return l;
        int mid = l + (r - l) / 2;
        pushdown(id, l, r);
        return x <= tree[id << 1] ? find_first(x, id << 1, l, mid)
                                  : find_first(x - tree[id << 1], id << 1 | 1, mid + 1, r);
    }

    int find_last(info x, int id, int l, int r) {
        if (l == r) return l;
        int mid = l + (r - l) / 2;
        pushdown(id, l, r);
        return x <= tree[id << 1 | 1] ? find_last(x, id << 1 | 1, mid + 1, r)
                                      : find_last(x - tree[id << 1 | 1], id << 1, l, mid);
    }

    template <class F>
    ll search(int q, bool reverse_scan, F& f, info& s, int id, int l, int r) {
        if (reverse_scan ? l > q : r < q) return reverse_scan ? (ll)first - 1 : (ll)last + 1;
        if (reverse_scan ? r <= q : q <= l) {
            info t = reverse_scan ? tree[id] + s : s + tree[id];
            if (f(t)) {
                s = t;
                return reverse_scan ? (ll)first - 1 : (ll)last + 1;
            }
            if (l == r) return l;
        }
        int mid = l + (r - l) / 2;
        pushdown(id, l, r);
        ll p = reverse_scan ? search(q, reverse_scan, f, s, id << 1 | 1, mid + 1, r)
                            : search(q, reverse_scan, f, s, id << 1, l, mid);
        if (p != (reverse_scan ? (ll)first - 1 : (ll)last + 1)) return p;
        return reverse_scan ? search(q, reverse_scan, f, s, id << 1, l, mid)
                            : search(q, reverse_scan, f, s, id << 1 | 1, mid + 1, r);
    }

public:
    void set() {
        first = 1;
        last = 0;
        tree.clear();
        pending.clear();
    }

    // Initialize [l,r] with f(i); omitted f gives info() at each leaf. O(n).
    template <class F>
    void set(int l, int r, F f) {
        ll n = (ll)r - l + 1;
        assert(0 <= n && n <= INT_MAX / 4);
        int m = n ? 2 << __lg(2 * n - 1) : 0;
        first = l;
        last = r;
        tree.assign(m, info());
        // Only internal nodes store pending actions.
        pending.assign(m / 2, lazt());
        if (n) build(1, first, last, f);
    }

    void set(int l, int r) {
        set(l, r, [](int) { return info(); });
    }

    template <class F>
    void setN(int n, F f) {
        set(1, n, move(f));
    }

    void setN(int n) { set(1, n); }

    // Point assignment; x is the complete leaf information.
    void upd(int p, const info& x) {
        apply(p, [&](info& v) { v = x; });
    }

    // Point addition; requires info+=info only when called.
    void add(int p, const info& x) {
        apply(p, [&](info& v) { v += x; });
    }

    // Apply f(info&) to one leaf, then rebuild its ancestors. O(log n).
    template <class F>
    void apply(int p, F f) {
        assert(first <= p && p <= last);
        modify(p, f, 1, first, last);
    }

    // Apply tag x to [l,r]; old tags are applied before x. O(log n).
    void add(int l, int r, const lazt& x) {
        assert(first <= l && (ll)l <= 1ll + r && r <= last);
        if (l <= r) modify(l, r, x, 1, first, last);
    }

    // Return merged info on [l,r], in left-to-right order. O(log n).
    info ask(int l, int r) {
        assert(first <= l && (ll)l <= 1ll + r && r <= last);
        return l <= r ? query(l, r, 1, first, last) : info();
    }

    info ask(int x) { return ask(x, x); }

    info ask() const { return tree.empty() ? info() : tree[1]; }

    // First prefix / last suffix reaching x; needs monotone <= and subtraction.
    // x must be reachable and strictly greater than the empty information.
    int find_first(info x) {
        assert(!tree.empty() && x <= tree[1]);
        return find_first(x, 1, first, last);
    }

    int find_last(info x) {
        assert(!tree.empty() && x <= tree[1]);
        return find_last(x, 1, first, last);
    }

    // Largest r with f(info of [l,r]) true; return {r,info}, empty r=l-1.
    // O(log n). f(empty) must be true; extension may only change true to false.
    template <class F>
    pair<ll, info> max_right(ll l, F f) {
        assert(first <= l && l <= (ll)last + 1);
        info s = info();
        bool ok = f(s);
        assert(ok);
        (void)ok;
        if (l == (ll)last + 1) return {l - 1, s};
        ll p = search((int)l, false, f, s, 1, first, last);
        return {p - 1, s};
    }

    // Smallest l with f(info of [l,r]) true; return {l,info}, empty l=r+1.
    // Same predicate requirements; the information keeps left-to-right order.
    template <class F>
    pair<ll, info> min_left(ll r, F f) {
        assert((ll)first - 1 <= r && r <= last);
        info s = info();
        bool ok = f(s);
        assert(ok);
        (void)ok;
        if (r == (ll)first - 1) return {r + 1, s};
        ll p = search((int)r, true, f, s, 1, first, last);
        return {p + 1, s};
    }
};

// end for data-structure/segment-tree/lazy.cpp
/////////////////////////
// !!!!! Search predicates must be monotone and accept empty info. !!!!
