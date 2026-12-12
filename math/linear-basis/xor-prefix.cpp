////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/linear-basis/xor-prefix.cpp
//
////////////////////////////////////////////////////////////////
struct Prefix_Xor_Basis {
    int m = 64, rank = 0, last = 0;
    vector<ull> a = vector<ull>(64);
    vector<int> pos = vector<int>(64);

    // Set bit width 0..64 and clear; default 64. set() retains the width.
    void setM(int _m) {
        assert(0 <= _m && _m <= 64);
        m = _m;
        rank = last = 0;
        a.assign(m, 0);
        pos.assign(m, 0);
    }

    void set() {
        rank = last = 0;
        fill(a.begin(), a.end(), 0);
        fill(pos.begin(), pos.end(), 0);
    }

    // Ids must be positive and strictly increasing. Return 0 if rank grows;
    // otherwise return the removed id, possibly the new element itself.
    int insert(ull x, int id) {
        assert(m == 64 || !(x >> m));
        assert(id > last);
        last = id;
        while (x) {
            int i = 63 - __builtin_clzll(x);
            if (!a[i]) {
                a[i] = x;
                pos[i] = id;
                rank++;
                return 0;
            }
            if (pos[i] < id) {
                swap(a[i], x);
                swap(pos[i], id);
            }
            x ^= a[i];
        }
        return id;
    }

    int get_rank(int l = 1) const {
        assert(l >= 1);
        if (l == 1) return rank;
        int ans = 0;
        for (int i = 0; i < m; i++)
            ans += pos[i] >= l;
        return ans;
    }

    bool contains(ull x, int l = 1) const {
        assert(l >= 1);
        while (x) {
            int i = 63 - __builtin_clzll(x);
            if (i >= m || pos[i] < l) return false;
            x ^= a[i];
        }
        return true;
    }

    ull ask(ull x = 0, int l = 1) const {
        assert(l >= 1);
        for (int i = m - 1; i >= 0; i--)
            if (pos[i] >= l) x = max(x, x ^ a[i]);
        return x;
    }

    // 所有异或结果按无符号数值去重升序，k 从 0 开始。O(m)，越界返回 nullopt。
    // 例：先依次插入 2 和 3，kth(1) 得到 1，kth(1,2) 得到 3。
    optional<ull> kth(ull k, int l = 1) const {
        int remaining = get_rank(l);
        if (remaining < 64 && (k >> remaining)) return nullopt;
        ull result = 0;
        for (int i = m - 1; i >= 0; --i)
            if (pos[i] >= l) {
                // 当前主元位恰好将剩余结果分成等大的两半。
                --remaining;
                if (((result >> i) ^ (k >> remaining)) & 1) result ^= a[i];
            }
        return result;
    }
};

// end for math/linear-basis/xor-prefix.cpp
/////////////////////////
// !!!!! Inserted values must fit m bits; ids must be positive and
// increasing. !!!!
