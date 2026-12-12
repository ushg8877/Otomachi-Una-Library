////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fhq-treap.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = int>
struct FHQ {
    mt19937_64 rnd{ull(chrono::steady_clock::now().time_since_epoch().count())};

    void seed(ull value) { rnd.seed(value); }

    int tot = 0;
    vector<int> ls{0}, rs{0}, siz{0};
    vector<type> key{type()}, tag{type()};
    vector<ll> val{0};

    inline void push(const int& id, const type& x) {
        assert(1 <= id && id <= tot);
        key[id] += x;
        tag[id] += x;
    }

    inline void pushup(const int& id) { siz[id] = siz[ls[id]] + siz[rs[id]] + 1; }

    inline void pushdown(const int& id) {
        if (!(tag[id] == type())) {
            if (ls[id]) push(ls[id], tag[id]);
            if (rs[id]) push(rs[id], tag[id]);
            tag[id] = type();
        }
    }

    void set() { setN(0); }

    void setN(int _n) {
        assert(0 <= _n && _n < INT_MAX);
        tot = _n;
        ls.assign(tot + 1, 0);
        rs.assign(tot + 1, 0);
        tag.assign(tot + 1, type());
        key.assign(tot + 1, type());
        siz.assign(tot + 1, 1);
        siz[0] = 0;
        val.resize(tot + 1);
        for (int i = 1; i <= tot; i++)
            val[i] = rnd();
    }

    inline int newnode(type x) {
        assert(tot < INT_MAX - 1);
        ++tot;
        ls.push_back(0);
        rs.push_back(0);
        tag.push_back(type());
        siz.push_back(1);
        key.push_back(move_if_noexcept(x));
        val.push_back(rnd());
        return tot;
    }

    int leftmost(int x) {
        while (ls[x])
            pushdown(x), x = ls[x];
        return x;
    }

    int rightmost(int x) {
        while (rs[x])
            pushdown(x), x = rs[x];
        return x;
    }

    int merge(int p, int q) {
        if (!p || !q) return p ? p : q;
        if (val[p] > val[q]) {
            pushdown(p);
            rs[p] = merge(rs[p], q);
            pushup(p);
            return p;
        } else {
            pushdown(q);
            ls[q] = merge(p, ls[q]);
            pushup(q);
            return q;
        }
    }

    void split_by_key(int rt, type k, int& p, int& q) { split_key(rt, k, p, q); }

private:
    void split_key(int rt, const type& k, int& p, int& q) {
        if (!rt) {
            p = q = 0;
            return;
        }
        pushdown(rt);
        if (k < key[rt]) {
            q = rt;
            split_key(ls[rt], k, p, ls[rt]);
        } else {
            p = rt;
            split_key(rs[rt], k, rs[rt], q);
        }
        pushup(rt);
    }

public:
    void split_by_size(int rt, int k, int& p, int& q) {
        assert(0 <= k && k <= siz[rt]);
        if (k == 0) {
            p = 0;
            q = rt;
            return;
        }
        if (k == siz[rt]) {
            p = rt;
            q = 0;
            return;
        }
        pushdown(rt);
        if (k <= siz[ls[rt]]) {
            q = rt;
            split_by_size(ls[rt], k, p, ls[rt]);
        } else {
            p = rt;
            split_by_size(rs[rt], k - 1 - siz[ls[rt]], rs[rt], q);
        }
        pushup(rt);
    }

    int merge_it(int p, int q) {
        // 允许键域交叠。优先级较大的根保留，另一棵树按该根的键值分裂。
        if (!p || !q) return p ? p : q;
        if (!(key[leftmost(q)] < key[rightmost(p)])) return merge(p, q);
        if (!(key[leftmost(p)] < key[rightmost(q)])) return merge(q, p);
        if (val[p] < val[q]) swap(p, q);
        int r, s;
        pushdown(p);
        split_by_key(q, key[p], r, s);
        ls[p] = merge_it(ls[p], r);
        rs[p] = merge_it(rs[p], s);
        pushup(p);
        return p;
    }

    void alldown(int id) {
        vector<int> stack;
        if (id) stack.push_back(id);
        while (!stack.empty()) {
            int u = stack.back();
            stack.pop_back();
            pushdown(u);
            if (ls[u]) stack.push_back(ls[u]);
            if (rs[u]) stack.push_back(rs[u]);
        }
    }
};

// end for data-structure/fhq-treap.cpp
/////////////////////////
