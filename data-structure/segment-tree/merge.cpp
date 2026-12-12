////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/merge.cpp
//
////////////////////////////////////////////////////////////////
// info() is identity; a+b merges adjacent intervals.
template <typename info = ll>
struct segt_merge {
private:
    vector<info> tree = vector<info>(1);
    vector<int> left{0}, right{0};
    int n = 0, tot = 0;

    inline void pushup(int id) { tree[id] = tree[left[id]] + tree[right[id]]; }

    int add(int x, const info& v, int id, int l, int r) {
        if (!id) {
            assert(tot < INT_MAX - 1);
            id = ++tot;
            tree.emplace_back();
            left.push_back(0);
            right.push_back(0);
        }
        if (l == r) {
            tree[id] += v;
            return id;
        }
        int mid = l + (r - l) / 2;
        if (x <= mid) {
            int t = add(x, v, left[id], l, mid);
            left[id] = t;
        } else {
            int t = add(x, v, right[id], mid + 1, r);
            right[id] = t;
        }
        pushup(id);
        return id;
    }

    info query(int query_left, int query_right, int id, int l, int r) const {
        if (!id || max(l, query_left) > min(r, query_right)) return info();
        if (query_left <= l && r <= query_right) return tree[id];
        int mid = l + (r - l) / 2;
        if (query_right <= mid) return query(query_left, query_right, left[id], l, mid);
        if (query_left > mid) return query(query_left, query_right, right[id], mid + 1, r);
        return query(query_left, query_right, left[id], l, mid) +
               query(query_left, query_right, right[id], mid + 1, r);
    }

    template <class F>
    void merge(int& u, int v, int l, int r, F& f) {
        // 任意一侧为空时可以直接移交整棵子树。
        if (!v) return;
        if (!u) {
            u = v;
            return;
        }
        if (l == r) {
            f(tree[u], tree[v], l);
            return;
        }
        int mid = l + (r - l) / 2;
        merge(left[u], left[v], l, mid, f);
        merge(right[u], right[v], mid + 1, r, f);
        pushup(u);
    }

    template <class F>
    ll search(int q, bool reverse_scan, F& f, info& s, int id, int l, int r) const {
        if (!id || (reverse_scan ? l > q : r < q)) return reverse_scan ? -1LL : (ll)n + 1;
        if (reverse_scan ? r <= q : q <= l) {
            info t = reverse_scan ? tree[id] + s : s + tree[id];
            if (f(t)) {
                s = move(t);
                return reverse_scan ? -1LL : (ll)n + 1;
            }
            if (l == r) return l;
        }
        int mid = l + ((ll)r - l) / 2;
        ll p = reverse_scan ? search(q, reverse_scan, f, s, right[id], mid + 1, r)
                            : search(q, reverse_scan, f, s, left[id], l, mid);
        if (p != (reverse_scan ? -1LL : (ll)n + 1)) return p;
        return reverse_scan ? search(q, reverse_scan, f, s, left[id], l, mid)
                            : search(q, reverse_scan, f, s, right[id], mid + 1, r);
    }

public:
    void reserve(size_t nodes) {
        assert(nodes < INT_MAX);
        tree.reserve(nodes + 1);
        left.reserve(nodes + 1);
        right.reserve(nodes + 1);
    }

    void setN(int _n) {
        assert(_n >= 0);
        n = _n;
        tot = 0;
        tree.assign(1, info());
        left.assign(1, 0);
        right.assign(1, 0);
    }

    // Add v to leaf x; info+=info is required only when called. O(log n).
    void add(int& id, int x, const info& v) {
        assert(0 <= x && x <= n);
        assert(0 <= id && id <= tot);
        id = add(x, v, id, 0, n);
    }

    // Return merged info on [l,r]; missing nodes contribute info(). O(log n).
    info ask(int rt, int l, int r) const {
        assert(0 <= rt && rt <= tot && 0 <= l && l <= r && r <= n);
        return query(l, r, rt, 0, n);
    }

    info ask(int rt, int x) const { return ask(rt, x, x); }

    // Consume y into x; f(info &a,const info &b,int p) merges shared leaves.
    // Missing branches are moved directly; total work is O(nodes consumed).
    template <class F>
    void merge(int& x, int& y, F f) {
        assert(0 <= x && x <= tot && 0 <= y && y <= tot && (&x != &y) && (!x || x != y));
        merge(x, y, 0, n, f);
        y = 0;
    }

    // Default leaf merge is a+=b.
    void merge(int& x, int& y) {
        merge(x, y, [](info& a, const info& b, int) { a += b; });
    }

    // Largest r with f(info of [l,r]) true; return {r,info}, empty r=l-1.
    // O(log n). f(empty) must be true; extension may only change true to false.
    template <class F>
    pair<ll, info> max_right(int rt, ll l, F f) const {
        assert(0 <= rt && rt <= tot && 0 <= l && l <= (ll)n + 1);
        info s = info();
        bool ok = f(s);
        assert(ok);
        (void)ok;
        if (l == (ll)n + 1) return {l - 1, s};
        ll p = search((int)l, false, f, s, rt, 0, n);
        return {p - 1, s};
    }

    // Smallest l with f(info of [l,r]) true; return {l,info}, empty l=r+1.
    // Same predicate requirements; the information keeps left-to-right order.
    template <class F>
    pair<ll, info> min_left(int rt, ll r, F f) const {
        assert(0 <= rt && rt <= tot && -1LL <= r && r <= n);
        info s = info();
        bool ok = f(s);
        assert(ok);
        (void)ok;
        if (r == -1LL) return {r + 1, s};
        ll p = search((int)r, true, f, s, rt, 0, n);
        return {p + 1, s};
    }
};

// end for data-structure/segment-tree/merge.cpp
/////////////////////////
// !!!!! merge consumes roots; do not reuse the old separate trees. !!!!
// !!!!! Search predicates must be monotone and accept empty info. !!!!
