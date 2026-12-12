////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/fast-set.cpp
//
////////////////////////////////////////////////////////////////
struct FastSet {
    vector<vector<ull>> a;
    int V = 0, B = 0;

    void setN(int _V) {
        assert(0 <= _V && _V < INT_MAX);
        V = _V + 1;
        a.clear();
        for (int n = V;;) {
            n = (n - 1) / 64 + 1;
            a.emplace_back(n, 0);
            if (n == 1) break;
        }
        B = (int)a.size() - 1;
    }

    // Build [0,limit] in O(limit) without propagating each insertion through the hierarchy.
    template <class Pred>
    void setN(int limit, Pred&& present) {
        setN(limit);
        for (int x = 0; x < V; ++x)
            if (present(x)) a[0][x >> 6] |= 1ULL << (x & 63);
        for (int h = 1; h <= B; ++h)
            for (size_t i = 0; i < a[h - 1].size(); ++i)
                if (a[h - 1][i]) a[h][i >> 6] |= 1ULL << (i & 63);
    }

    bool empty() const { return a.empty() || !a.back()[0]; }

    inline bool operator[](int x) const {
        assert(0 <= x && x < V);
        return a[0][x >> 6] >> (x & 63) & 1;
    }

    vector<int> to_vector() const {
        vector<int> I;
        if (a.empty()) return I;
        for (int i = 0; i < (int)a[0].size(); i++)
            for (ull x = a[0][i]; x; x &= x - 1)
                I.push_back(i * 64 + first_bit(x));
        return I;
    }

    void insert(int x) {
        assert(0 <= x && x < V);
        for (int i = 0; i <= B; i++) {
            ull &word = a[i][x >> 6], old = word;
            word |= 1ull << (x & 63);
            if (old) break;
            x >>= 6;
        }
    }

    void erase(int x) {
        assert(0 <= x && x < V);
        if (!(*this)[x]) return;
        for (int i = 0; i <= B; i++) {
            a[i][x >> 6] &= ~(1ull << (x & 63));
            if (a[i][x >> 6]) break;
            x >>= 6;
        }
    }

    int prev(int x) const {
        // find the first element <= x, if no, return -1
        if (x < 0 || a.empty()) return -1;
        chkmin(x, V - 1);
        for (int h = 0; h <= B; h++) {
            if (x < 0 || (x >> 6) >= (int)a[h].size()) break;
            ull f = a[h][x >> 6] << (63 - (x & 63));
            if (!f) {
                x = (x >> 6) - 1;
                continue;
            }
            x -= 63 - last_bit(f);
            for (int g = h - 1; g >= 0; g--) {
                x <<= 6;
                x += last_bit(a[g][x >> 6]);
            }
            return x;
        }
        return -1;
    }

    int next(int x) const {
        // find the first element >=x, if no, return -1
        if (x >= V || a.empty()) return -1;
        chkmax(x, 0);
        for (int h = 0; h <= B; h++) {
            if (x < 0 || (x >> 6) >= (int)a[h].size()) break;
            ull f = a[h][x >> 6] >> (x & 63);
            if (!f) {
                x = (x >> 6) + 1;
                continue;
            }
            x += first_bit(f);
            for (int g = h - 1; g >= 0; g--) {
                x <<= 6;
                x += first_bit(a[g][x >> 6]);
            }
            return x;
        }
        return -1;
    }

    inline int front() const { return next(0); }

    inline int back() const { return prev(V - 1); }
};

// end for data-structure/fast-set.cpp
/////////////////////////
// !!!!! Requires chkmin/chkmax/first_bit/last_bit from basic/template.cpp. !!!!
