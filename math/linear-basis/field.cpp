////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/linear-basis/field.cpp
//
////////////////////////////////////////////////////////////////
template <typename T>
struct Linear_Basis {
    static_assert(!is_integral_v<T> && !is_floating_point_v<T>, "use an exact field type");
    int n = 0, rank = 0;
    vector<vector<T>> a;

    void setN(int _n) {
        assert(_n >= 0);
        n = _n;
        rank = 0;
        a.assign(n, {});
    }

    // 消去已有主元；返回无法继续消去的最高位，无剩余则返回 -1。
    int reduce(vector<T>& x) const {
        assert(x.size() == (size_t)n);
        for (int i = n - 1; i >= 0; --i)
            if (x[i]) {
                if (a[i].empty()) return i;
                T scale = x[i];
                for (int j = 0; j < i; ++j)
                    x[j] -= scale * a[i][j];
                x[i] = T(0);
            }
        return -1;
    }

    bool insert(vector<T> x) {
        assert(x.size() == (size_t)n);
        if (rank == n) return false;
        int pivot = reduce(x);
        if (pivot < 0) return false;
        T scale = T(1) / x[pivot];
        for (int j = 0; j < pivot; ++j)
            x[j] *= scale;
        x[pivot] = T(1);
        x.resize(pivot + 1);
        a[pivot] = move(x);
        ++rank;
        return true;
    }

    bool contains(vector<T> x) const {
        assert(x.size() == (size_t)n);
        return rank == n || reduce(x) < 0;
    }

    int merge(const Linear_Basis& other) {
        assert(n == other.n);
        int old = rank;
        for (const auto& row : other.a)
            if (!row.empty() && rank < n) {
                auto v = row;
                v.resize(n, T(0));
                insert(move(v));
            }
        return rank - old;
    }
};

// end for math/linear-basis/field.cpp
/////////////////////////
// !!!!! T must be an exact field type, such as mint with a prime modulus. !!!!
