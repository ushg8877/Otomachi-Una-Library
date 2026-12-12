////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/segment-tree/point.cpp
//
////////////////////////////////////////////////////////////////
// info() is the empty identity; a+b merges adjacent intervals.
template <typename info = ll>
struct segt {
private:
    int first = 1, last = 0, base = 1;
    vector<info> tree;

    // Padded leaves contribute info(). Direction also determines operand order.
    template <bool Reverse, class Pred>
    pair<ll, info> boundary(ll start, Pred& accept) const {
        info sum{};
        assert(accept(sum));
        if (Reverse ? start < first : start > last) return {start + (Reverse ? 1 : -1), sum};
        int p = base + int(start - first);
        do {
            // 上跳到以当前端点为边界的最大完整块，反向扫描时交换左右顺序。
            while (p > 1 && (p & 1) == Reverse)
                p >>= 1;
            info next = Reverse ? tree[p] + sum : sum + tree[p];
            if (!accept(next)) {
                // 当前块首次越界。下探时只跳过仍满足谓词的整棵子树。
                while (p < base) {
                    p = 2 * p + Reverse;
                    info part = Reverse ? tree[p] + sum : sum + tree[p];
                    if (accept(part)) {
                        sum = move(part);
                        p ^= 1;
                    }
                }
                return {(ll)first + p - base + (Reverse ? 1 : -1), sum};
            }
            sum = move(next);
            if constexpr (Reverse) {
                if ((p & (p - 1)) == 0) break;
                --p;
            } else {
                ++p;
                if ((p & (p - 1)) == 0) break;
            }
        } while (true);
        return {Reverse ? first : last, sum};
    }

    int locate(info x, bool reverse) const {
        assert(!tree.empty() && x <= tree[1]);
        int i = 1;
        while (i < base) {
            i = 2 * i + reverse;
            if (!(x <= tree[i])) {
                x = x - tree[i];
                i ^= 1;
            }
        }
        return first + (i - base);
    }

public:
    void set() {
        first = 1;
        last = 0;
        base = 1;
        tree.clear();
    }

    // Iterative build, O(n). setN(n) keeps the legacy 1..n convention.
    template <class F>
    void set(int l, int r, F f) {
        ll n = (ll)r - l + 1;
        assert(0 <= n && n <= INT_MAX / 4);
        first = l;
        last = r;
        base = 1;
        while (base < n)
            base *= 2;
        tree.assign(n ? 2 * base : 0, info());
        for (int i = 0; i < n; ++i)
            tree[base + i] = f(first + i);
        for (int i = base - 1; i; --i)
            tree[i] = tree[2 * i] + tree[2 * i + 1];
    }

    void set(int l, int r) {
        set(l, r, [](int) { return info(); });
    }

    template <class F>
    void setN(int n, F f) {
        set(1, n, move(f));
    }

    void setN(int n) { set(1, n); }

    template <class F>
    void apply(int p, F f) {
        assert(first <= p && p <= last);
        int i = base + (p - first);
        f(tree[i]);
        while (i > 1) {
            i /= 2;
            tree[i] = tree[2 * i] + tree[2 * i + 1];
        }
    }

    void upd(int p, const info& x) {
        apply(p, [&](info& v) { v = x; });
    }

    void add(int p, const info& x) {
        apply(p, [&](info& v) { v += x; });
    }

    info ask(int l, int r) const {
        assert(first <= l && (ll)l <= 1ll + r && r <= last);
        if (l > r) return info();
        info left{}, right{};
        for (int i = base + (l - first), j = base + (r - first) + 1; i < j; i /= 2, j /= 2) {
            // 右侧选出的块按从右向左的顺序出现，所以必须前插。
            if (i & 1) left = left + tree[i++];
            if (j & 1) right = tree[--j] + right;
        }
        return left + right;
    }

    info ask(int p) const {
        assert(first <= p && p <= last);
        return tree[base + (p - first)];
    }

    info ask() const { return tree.empty() ? info() : tree[1]; }

    // Prefix/suffix searches require nonnegative values and a reachable positive target.
    int find_first(info x) const { return locate(x, false); }

    int find_last(info x) const { return locate(x, true); }

    // Largest r (smallest l) with f([l,r]) true. Return both the boundary and aggregate.
    template <class F>
    pair<ll, info> max_right(ll l, F f) const {
        assert(first <= l && l <= (ll)last + 1);
        return boundary<false>(l, f);
    }

    template <class F>
    pair<ll, info> min_left(ll r, F f) const {
        assert((ll)first - 1 <= r && r <= last);
        return boundary<true>(r, f);
    }
};

// end for data-structure/segment-tree/point.cpp
/////////////////////////
// !!!!! Search predicates must be monotone and accept empty info. !!!!
