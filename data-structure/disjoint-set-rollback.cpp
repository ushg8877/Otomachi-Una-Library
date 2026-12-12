////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/disjoint-set-rollback.cpp
//
////////////////////////////////////////////////////////////////
struct unionfind {
    int n = 0;
    vector<int> fa, siz;

    inline void setN(int _n) {
        // saved addresses must not survive setN()
        assert(version() == 0);
        assert(0 <= _n && _n < INT_MAX);
        n = _n;
        fa.resize(n + 1);
        iota(fa.begin(), fa.end(), 0);
        siz.assign(n + 1, 1);
        siz[0] = 0;
    }

    int find(int x) const {
        assert(1 <= x && x <= n);
        while (x != fa[x])
            x = fa[x];
        return x;
    }

    bool same(int u, int v) const { return find(u) == find(v); }

    int size(int u) const { return siz[find(u)]; }

    inline int merge(int x, int y) {
        assert(1 <= min(x, y) && max(x, y) <= n);
        if (fa[x] == fa[y]) return 0;
        x = find(x), y = find(y);
        if (x == y) return 0;
        if (siz[x] < siz[y]) swap(x, y);
        save(siz[x]);
        save(fa[y]);
        siz[x] += siz[y];
        fa[y] = x;
        return x;
    }
};

// end for data-structure/disjoint-set-rollback.cpp
/////////////////////////
// !!!!! Paste data-structure/rollback-int.cpp first. !!!!
