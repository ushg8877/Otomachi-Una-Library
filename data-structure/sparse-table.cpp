////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/sparse-table.cpp
//
////////////////////////////////////////////////////////////////
// cmp(x,y) means y is better; pass a comparator to the constructor.
template <typename T = int, typename F = less<T>>
struct ST_table {
    F cmp;

    ST_table(F f = F()) : cmp(move(f)) {}

    int n = 0;
    vector<vector<T>> a;

    void setN(int _n) {
        assert(1 <= _n && _n < INT_MAX);
        n = _n;
        a.resize(__lg(n) + 1);
        for (int k = 0; k < (int)a.size(); k++)
            a[k].assign(n - (1 << k) + 2, T());
    }

    T chk(const T& x, const T& y) const { return cmp(x, y) ? y : x; }

    // Load 0-based input; the legacy ask(l,r) interface is 1-based.
    void build(const vector<T>& values) {
        assert(!values.empty() && values.size() < INT_MAX);
        setN(int(values.size()));
        copy(values.begin(), values.end(), a[0].begin() + 1);
        build();
    }

    T query(int l, int r) const { return ask(l + 1, r + 1); }

    // Build from a[0][1..n]; O(n log n) time / space.
    void build() {
        assert(n > 0);
        for (int i = 1; i < (int)a.size(); i++)
            for (int j = 1; j <= n - (1 << i) + 1; j++)
                a[i][j] = chk(a[i - 1][j], a[i - 1][j + (1 << (i - 1))]);
    }

    // Query nonempty inclusive [l,r]; O(1).
    T ask(int l, int r) const {
        assert(1 <= l && l <= r && r <= n);
        int k = __lg(r - l + 1);
        return chk(a[k][l], a[k][r - (1 << k) + 1]);
    }
};

// end for data-structure/sparse-table.cpp
/////////////////////////
