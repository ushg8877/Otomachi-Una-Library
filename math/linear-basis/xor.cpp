////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/linear-basis/xor.cpp
//
////////////////////////////////////////////////////////////////
struct Xor_Basis {
    int m = 64, rank = 0;
    vector<ull> a = vector<ull>(64);

    // Set bit width 0..64 and clear; default 64. set() retains the width.
    void setM(int _m) {
        assert(0 <= _m && _m <= 64);
        m = _m;
        rank = 0;
        a.assign(m, 0);
    }

    void set() {
        rank = 0;
        fill(a.begin(), a.end(), 0);
    }

    bool insert(ull x) {
        assert(m == 64 || !(x >> m));
        while (x) {
            int i = 63 - __builtin_clzll(x);
            if (a[i])
                x ^= a[i];
            else {
                a[i] = x;
                rank++;
                return true;
            }
        }
        return false;
    }

    bool contains(ull x) const {
        while (x) {
            int i = 63 - __builtin_clzll(x);
            if (i >= m || !a[i]) return false;
            x ^= a[i];
        }
        return true;
    }

    // Maximize x xor span; bits above m in x remain unchanged.
    ull ask(ull x = 0) const {
        for (int i = m - 1; i >= 0; i--)
            x = max(x, x ^ a[i]);
        return x;
    }

    // 合并后返回新增的秩，要求位宽相同。
    int merge(const Xor_Basis& other) {
        assert(m == other.m);
        int old = rank;
        for (ull x : other.a)
            if (x && rank < m) insert(x);
        return rank - old;
    }

    // 第 k 小的不同异或结果，包含空集 0，k 从 0 开始。例：插入 2 和 3 后 kth(1)==1。
    optional<ull> kth(ull k) const {
        if (rank < 64 && (k >> rank)) return nullopt;
        int remaining = rank;
        ull result = 0;
        for (int i = m - 1; i >= 0; --i)
            if (a[i]) {
                // 不必预先消成最简基。主元位为 0/1 的剩余结果各占一半。
                --remaining;
                if (((result >> i) ^ (k >> remaining)) & 1) result ^= a[i];
            }
        return result;
    }
};

// end for math/linear-basis/xor.cpp
/////////////////////////
// !!!!! Inserted values must fit m bits. !!!!
