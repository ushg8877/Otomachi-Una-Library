////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/ordered-disjoint-interval-tree-fast.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = int>
struct Fast_ODT {
    struct seg {
        int l, r;
        type c;
    };

private:
    vector<type> a;
    int n = 0;
    // 每一段只在右端点存颜色。ends.next(x) 定位包含 x 的段。
    FastSet ends;

    void cut(int y) {
        if (ends[y]) return;
        a[y] = a[ends.next(y)];
        ends.insert(y);
    }

public:
    void setN(int _n, const type& v = type(-1)) {
        assert(1 <= _n && _n < INT_MAX);
        n = _n;
        a.assign(n + 1, type());
        ends.setN(n);
        ends.insert(n);
        a[n] = v;
    }

    decltype(auto) get(int pos) const {
        assert(1 <= pos && pos <= n);
        return a[ends.next(pos)];
    }

    vector<seg> assign(int l, int r, const type& c) { return insert(l, r, c); }

    vector<seg> extract(int l, int r) const {
        assert(1 <= l && l <= r && r <= n);
        vector<seg> pieces;
        for (int i = l, j; i <= r;) {
            j = ends.next(i);
            pieces.push_back({i, min(j, r), a[j]});
            i = j + 1;
        }
        return pieces;
    }

    vector<seg> insert(int l, int r, const type& c) {
        // 先对齐两端，再删除内部的段末标记。返回本次覆盖的旧段。
        assert(1 <= l && l <= r && r <= n);
        cut(l - 1);
        cut(r);
        vector<seg> pieces;
        for (int i = l, j; i <= r;) {
            j = ends.next(i);
            if (j != r) ends.erase(j);
            pieces.push_back({i, j, a[j]});
            i = j + 1;
        }
        a[r] = c;
        return pieces;
    }
};

// end for data-structure/ordered-disjoint-interval-tree-fast.cpp
/////////////////////////
// !!!!! Paste data-structure/fast-set.cpp first. !!!!
