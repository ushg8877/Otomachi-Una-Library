////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/coordinate-compression.cpp
//
////////////////////////////////////////////////////////////////
// compress<int> 保留旧版 1-based 写法。compress<int,0> 使用 0-based。
template <typename T, int Base = 1, class Compare = less<>>
struct compress {
    static_assert(Base == 0 || Base == 1);
    Compare before{};

    void reserve(int n) {
        assert(n >= 0);
        I.reserve(n);
        II.reserve(n);
    }

    vector<T> I;
    vector<T*> II;

    // 登记的可写整数在 build 时原地替换为秩，引用需要保持有效。
    void set() {
        I.clear();
        II.clear();
    }

    void pb(T& x) {
        I.push_back(x);
        if constexpr (is_arithmetic_v<T>) II.push_back(&x);
    }

    void pb(const T& x) { I.push_back(x); }

    int id(const T& x) const {
        auto it = lower_bound(I.begin(), I.end(), x, before);
        assert(it != I.end() && !before(x, *it));
        return int(it - I.begin()) + Base;
    }

    // Inserting new values and rebuilding may change every compressed id.
    void build() {
        if (!is_sorted(I.begin(), I.end(), before)) sort(I.begin(), I.end(), before);
        auto equal = [&](const auto& a, const auto& b) {
            return !before(a, b) && !before(b, a);
        };
        I.erase(unique(I.begin(), I.end(), equal), I.end());
        // 只有通过可写引用登记的值才需要回填，允许同一变量多次登记。
        if constexpr (is_arithmetic_v<T>) {
            vector<int> a;
            a.reserve(II.size());
            for (auto p : II)
                a.push_back(id(*p));
            for (int i = 0; i < (int)II.size(); i++)
                *II[i] = a[i];
        }
        II.clear();
    }

    int size() const { return I.size(); }

    array<int, 2> range(const T& l, const T& r) const {
        int a = lower_bound(I.begin(), I.end(), l, before) - I.begin();
        int b = upper_bound(I.begin(), I.end(), r, before) - I.begin();
        return {a + Base, b + Base - 1};
    }

    T operator[](int x) const {
        assert(Base <= x && x - Base < int(I.size()));
        return I[x - Base];
    }
};

// end for basic/coordinate-compression.cpp
/////////////////////////
