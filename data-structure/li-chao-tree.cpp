////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/li-chao-tree.cpp
//
////////////////////////////////////////////////////////////////
template <typename T = ll>
struct lichao {
    struct line {
        T k, b;

        T f(ll x) const { return k * x + b; }
    };

    T inf = T(2000000000000000000LL);
    int vl = -1000000000, vr = 1000000000;
    vector<int> ls{0}, rs{0}, p{0};
    int tot = 0, cnt = 0, rt = 0;
    vector<line> L{{0, inf}};

    inline T gv(const int& id, const ll& v) const { return L[id].f(v); }

    // Clear lines, retaining the domain and infinity.
    void set() {
        ls.assign(1, 0);
        rs.assign(1, 0);
        p.assign(1, 0);
        L.assign(1, {0, inf});
        tot = cnt = rt = 0;
    }

    // Set inclusive integer coordinates [l,r] and the empty-query value.
    void setRange(int l, int r, T x) {
        assert(l <= r);
        vl = l;
        vr = r;
        inf = x;
        set();
    }

    int new_node() {
        assert(tot < INT_MAX - 1);
        ls.push_back(0);
        rs.push_back(0);
        p.push_back(0);
        return ++tot;
    }

    int add(int x, int id, int l, int r) {
        if (!id) id = new_node();
        if (l == r) {
            if (gv(x, l) < gv(p[id], l)) p[id] = x;
            return id;
        }
        int mid = l + ((ll)r - l) / 2;
        if (gv(x, mid) < gv(p[id], mid)) swap(x, p[id]);
        if (gv(x, l) < gv(p[id], l)) {
            int t = add(x, ls[id], l, mid);
            ls[id] = t;
        } else if (gv(x, r) < gv(p[id], r)) {
            int t = add(x, rs[id], mid + 1, r);
            rs[id] = t;
        }
        return id;
    }

    int upd(int x, int ql, int qr, int id, int l, int r) {
        if (max(ql, l) > min(r, qr)) return id;
        if (!id) id = new_node();
        if (ql <= l && r <= qr) return add(x, id, l, r);
        int mid = l + ((ll)r - l) / 2;
        if (ql <= mid) {
            int a = upd(x, ql, qr, ls[id], l, mid);
            ls[id] = a;
        }
        if (mid < qr) {
            int b = upd(x, ql, qr, rs[id], mid + 1, r);
            rs[id] = b;
        }
        return id;
    }

    T ask(int x, int id, int l, int r) const {
        T ans = inf;
        while (id) {
            ans = min(ans, gv(p[id], x));
            if (l == r) break;
            int mid = int(l + ((ll)r - l) / 2);
            if (x <= mid) {
                id = ls[id];
                r = mid;
            } else {
                id = rs[id];
                l = mid + 1;
            }
        }
        return ans;
    }

    //////////////////////////////////////////////////

    // Insert a line on the full domain. O(log(vr-vl+1)).
    void add(line x) {
        assert(cnt < INT_MAX - 1);
        L.push_back(x);
        rt = add(++cnt, rt, vl, vr);
    }

    // Insert on inclusive [l,r]. O(log^2(vr-vl+1)).
    void add(line x, int l, int r) {
        assert(vl <= l && l <= r && r <= vr && cnt < INT_MAX - 1);
        L.push_back(x);
        rt = upd(++cnt, l, r, rt, vl, vr);
    }

    // Query the minimum at x; return inf when no line covers x. O(log V).
    T ask(int x) const {
        assert(vl <= x && x <= vr);
        return ask(x, rt, vl, vr);
    }
};

// end for data-structure/li-chao-tree.cpp
/////////////////////////
// !!!!! Every k*x+b must fit T and be <= the configured infinity. !!!!
