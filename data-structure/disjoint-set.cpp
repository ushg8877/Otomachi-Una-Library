////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/disjoint-set.cpp
//
////////////////////////////////////////////////////////////////
struct DSU {
    int n = 0, parts = 0;

    int components() const { return parts; }

    vector<int> fa, siz;

    void set() { setN(0); }

    void setN(int _n) {
        assert(0 <= _n && _n < INT_MAX);
        n = parts = _n;
        fa.resize(n + 1);
        iota(fa.begin(), fa.end(), 0);
        siz.assign(n + 1, 1);
        siz[0] = 0;
    }

    inline int find(int x) {
        assert(1 <= x && x <= n);
        while (x != fa[x])
            x = fa[x] = fa[fa[x]];
        return x;
    }

    inline int merge(int x, int y) {
        assert(1 <= min(x, y) && max(x, y) <= n);
        if (fa[x] == fa[y]) return 0;
        x = find(x), y = find(y);
        if (x == y) return 0;
        if (siz[x] < siz[y]) swap(x, y);
        siz[x] += siz[y];
        fa[y] = x;
        --parts;
        return x;
    }

    inline bool same(int x, int y) {
        assert(1 <= min(x, y) && max(x, y) <= n);
        return fa[x] == fa[y] || find(x) == find(y);
    }

    int size(int x) { return siz[find(x)]; }

    // Return all components; vertices in each component are increasing. O(n alpha(n)).
    vector<vector<int>> groups() {
        vector<int> id(n + 1, -1);
        vector<vector<int>> ans;
        ans.reserve(parts);
        for (int i = 1; i <= n; i++)
            if (fa[i] == i) {
                id[i] = ans.size();
                ans.push_back({});
                ans.back().reserve(siz[i]);
            }
        for (int i = 1; i <= n; i++)
            ans[id[find(i)]].push_back(i);
        return ans;
    }
};

// end for data-structure/disjoint-set.cpp
/////////////////////////
