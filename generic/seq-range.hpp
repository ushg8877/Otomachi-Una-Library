#pragma once
#include "seq-base.hpp"
#include "range.hpp"
#include "group-range.hpp"

namespace cp {
namespace seq {
// 以下区间均为 0-based 闭区间。op 是可保存状态的结合运算，接收两个 const T&。
// auto st=build_st(a,[](int x,int y){return std::min(x,y);}); int mn=st.query(2,5);
// auto fw=build_fenwick(a); fw.add(3,2); auto s=fw.query(1,3);
// auto tr=build_segtree(a,std::plus<int>{},0); tr.set(0,5); auto s=tr.query(0,3);
// auto lazy=build_lazy_segtree<cp::RangeSumInfo<int>,cp::AffineTag<int>>(leaves);
// lazy.apply(0,2,{1,7}); auto s=lazy.query(0,2).sum;
template <class T, class Op>
auto build_st(const std::vector<T>& a, Op op) {
    return cp::SparseTable<T, Op>(a, std::move(op));
}

template <class T>
auto build_fenwick(const std::vector<T>& a) {
    return cp::Fenwick<T>(a);
}

template <class T, class Op>
auto build_segtree(const std::vector<T>& a, Op op, T e) {
    return cp::SegTree<T, Op>(a, std::move(op), std::move(e));
}

template <class Info, class Tag, class T>
auto build_lazy_segtree(const std::vector<T>& a) {
    if constexpr (std::is_same_v<T, Info>)
        return cp::LazySegTree<Info, Tag>(a);
    else
        return cp::LazySegTree<Info, Tag>(int(a.size()), [&](int i) { return Info(a[i]); });
}

namespace range_index_detail {
template <class T>
struct Alphabet {
    std::vector<T> values;

    explicit Alphabet(const std::vector<T>& a) : values(a) {
        std::sort(values.begin(), values.end());
        auto ends = std::unique(values.begin(), values.end(),
                                [](const T& a, const T& b) { return !(a < b) && !(b < a); });
        values.erase(ends, values.end());
    }

    int lower(const T& x) const {
        return static_cast<int>(std::lower_bound(values.begin(), values.end(), x) - values.begin());
    }

    int upper(const T& x) const {
        return static_cast<int>(std::upper_bound(values.begin(), values.end(), x) - values.begin());
    }
};

inline void bounds(int l, int r, int n) {
    assert(0 <= l && l <= n && l - 1 <= r && r < n);
    (void)l;
    (void)r;
    (void)n;
}
} // namespace range_index_detail

// 静态主席树。kth(l,r,k) 的 k 从 0 数；distinct(l,r) 为不同值个数。
// 对值序及“上次出现位置”分别建前缀版本。O(n log n) 时间与空间，查询 O(log n)。
// auto p=build_persistent_segtree(std::vector<int>{3,1,3}); p.kth(0,2,1)==3，p.distinct(0,2)==2。
template <class T>
class PersistentRanges {
    int n;
    range_index_detail::Alphabet<T> alphabet;

    struct Node {
        int child[2] = {0, 0};
        int count = 0;
    };

    std::vector<Node> pool{{}};
    std::vector<int> by_value{0}, by_previous{0};

    int insert(int old, int lo, int hi, int pos) {
        if (pool.size() >= INT_MAX) throw std::length_error("persistent node pool too large");
        int id = static_cast<int>(pool.size());
        Node copy = pool[old];
        ++copy.count;
        pool.push_back(copy);
        if (lo != hi) {
            int mid = lo + (hi - lo) / 2, side = pos > mid;
            int child = insert(copy.child[side], side ? mid + 1 : lo, side ? hi : mid, pos);
            pool[id].child[side] = child;
        }
        return id;
    }

    int left_count(int a, int b) const { return pool[pool[b].child[0]].count - pool[pool[a].child[0]].count; }

public:
    explicit PersistentRanges(const std::vector<T>& a) : n(static_cast<int>(a.size())), alphabet(a) {
        assert(a.size() <= INT_MAX);
        int sigma = static_cast<int>(alphabet.values.size());
        // 每次插入仅复制根到叶的路径。预留两棵树的路径总上界，避免节点池倍增。
        auto depth = [](int width) {
            int d = 1;
            while (width > 1) {
                width -= width / 2;
                ++d;
            }
            return d;
        };
        std::size_t nodes = 1 + a.size() * (depth(sigma) + depth(n));
        if (nodes <= INT_MAX) pool.reserve(nodes);
        by_value.reserve(a.size() + 1);
        by_previous.reserve(a.size() + 1);
        std::vector<int> last(sigma, -1);
        for (int i = 0; i < n; ++i) {
            int x = alphabet.lower(a[i]);
            by_value.push_back(insert(by_value.back(), 0, sigma - 1, x));
            by_previous.push_back(insert(by_previous.back(), 0, n - 1, last[x] + 1));
            last[x] = i;
        }
    }

    T kth(int l, int r, int k) const {
        range_index_detail::bounds(l, r, n);
        assert(0 <= k && k <= r - l);
        int a = by_value[l], b = by_value[r + 1], lo = 0, hi = static_cast<int>(alphabet.values.size()) - 1;
        while (lo < hi) {
            int mid = lo + (hi - lo) / 2, count = left_count(a, b), side = k >= count;
            if (side) {
                k -= count;
                lo = mid + 1;
            } else
                hi = mid;
            a = pool[a].child[side];
            b = pool[b].child[side];
        }
        return alphabet.values[lo];
    }

    int distinct(int l, int r) const {
        range_index_detail::bounds(l, r, n);
        if (l > r) return 0;
        int a = by_previous[l], b = by_previous[r + 1], lo = 0, hi = n - 1, total = 0;
        // 每个值只有区间内首次出现的位置满足 prev+1 <= l。
        while (lo < hi) {
            int mid = lo + (hi - lo) / 2, side = l > mid;
            if (side) {
                total += left_count(a, b);
                lo = mid + 1;
            } else
                hi = mid;
            a = pool[a].child[side];
            b = pool[b].child[side];
        }
        return total + pool[b].count - pool[a].count;
    }
};

template <class T>
auto build_persistent_segtree(const std::vector<T>& a) {
    return PersistentRanges<T>(a);
}

// 静态小波矩阵。k 从 0 数，rank 统计等于 x 的个数；前驱/后继为严格小于/大于 x 的最近值。
// 建立 O(n log n)，每层仅用约 1.5n 位保存位图和块前缀；查询 O(log(sigma+1))。
// auto w=build_wavelet_matrix(std::vector<int>{3,1,3}); w.rank(0,2,3)==2，*w.predecessor(0,2,3)==1。
template <class T>
class WaveletMatrix {
    int n, levels = 0;
    range_index_detail::Alphabet<T> alphabet;

    struct Layer {
        std::vector<std::uint64_t> bits;
        std::vector<int> prefix;
        int zeros;

        // [0,p) 中的 1。块边界直接返回前缀，允许 p==n 且 64 | n。
        int ones(int p) const {
            int word = p >> 6, rem = p & 63;
            return prefix[word] + (rem ? __builtin_popcountll(bits[word] & ((1ULL << rem) - 1)) : 0);
        }
    };

    std::vector<Layer> layer;

    int count_below(int l, int r, int code) const {
        range_index_detail::bounds(l, r, n);
        if (code == 0) return 0;
        if (code >= static_cast<int>(alphabet.values.size())) return r - l + 1;
        ++r;
        int total = 0;
        for (int i = 0; i < levels; ++i) {
            const auto& row = layer[i];
            int x = row.ones(l), y = row.ones(r);
            if (code >> (levels - 1 - i) & 1) {
                total += (r - l) - (y - x);
                l = row.zeros + x;
                r = row.zeros + y;
            } else {
                l -= x;
                r -= y;
            }
        }
        return total;
    }

public:
    explicit WaveletMatrix(const std::vector<T>& a) : n(static_cast<int>(a.size())), alphabet(a) {
        assert(a.size() <= INT_MAX);
        while ((1ULL << levels) < alphabet.values.size())
            ++levels;
        layer.reserve(levels);
        std::vector<int> data(n), next(n);
        for (int i = 0; i < n; ++i)
            data[i] = alphabet.lower(a[i]);
        for (int bit = levels - 1; bit >= 0; --bit) {
            auto& row = layer.emplace_back();
            row.bits.resize((a.size() + 63) / 64);
            for (int i = 0; i < n; ++i)
                row.bits[i >> 6] |= std::uint64_t(data[i] >> bit & 1) << (i & 63);
            row.prefix.resize(row.bits.size() + 1);
            for (std::size_t i = 0; i < row.bits.size(); ++i)
                row.prefix[i + 1] = row.prefix[i] + __builtin_popcountll(row.bits[i]);
            row.zeros = n - row.prefix.back();
            int left = 0, right = row.zeros;
            for (int x : data)
                next[(x >> bit & 1) ? right++ : left++] = x;
            data.swap(next);
        }
    }

    T kth(int l, int r, int k) const {
        range_index_detail::bounds(l, r, n);
        assert(0 <= k && k <= r - l);
        ++r;
        int code = 0;
        for (const auto& row : layer) {
            int x = row.ones(l), y = row.ones(r), count = (r - l) - (y - x);
            code *= 2;
            if (k < count) {
                l -= x;
                r -= y;
            } else {
                ++code;
                k -= count;
                l = row.zeros + x;
                r = row.zeros + y;
            }
        }
        return alphabet.values[code];
    }

    int count_less(int l, int r, const T& x) const { return count_below(l, r, alphabet.lower(x)); }

    int rank(int l, int r, const T& x) const {
        range_index_detail::bounds(l, r, n);
        int code = alphabet.lower(x);
        if (code == int(alphabet.values.size()) || x < alphabet.values[code]) return 0;
        ++r;
        // 只沿目标编码的一条路径下降，区间长度就是出现次数。
        for (int i = 0; i < levels && l < r; ++i) {
            const auto& row = layer[i];
            int before = row.ones(l), through = row.ones(r);
            if (code >> (levels - 1 - i) & 1) {
                l = row.zeros + before;
                r = row.zeros + through;
            } else {
                l -= before;
                r -= through;
            }
        }
        return r - l;
    }

    // 闭区间 [l,r] 内值属于 [lo,hi) 的元素个数。
    int count_range(int l, int r, const T& lo, const T& hi) const {
        return lo < hi ? count_less(l, r, hi) - count_less(l, r, lo) : 0;
    }

    std::optional<T> predecessor(int l, int r, const T& x) const {
        int k = count_less(l, r, x);
        if (!k) return std::nullopt;
        return kth(l, r, k - 1);
    }

    std::optional<T> successor(int l, int r, const T& x) const {
        int k = count_below(l, r, alphabet.upper(x));
        if (k == r - l + 1) return std::nullopt;
        return kth(l, r, k);
    }
};

template <class T>
auto build_wavelet_matrix(const std::vector<T>& a) {
    return WaveletMatrix<T>(a);
}

namespace range_index_detail {
template <class Add, class Remove>
void move_window(int& left, int& right, int l, int r, Add& add, Remove& remove) {
    while (left > l)
        add(--left);
    while (right < r)
        add(right++);
    while (left < l)
        remove(left++);
    while (right > r)
        remove(--right);
}
} // namespace range_index_detail

// 普通莫队。初态为空；加入/删除调用 f(index,value)，report(id) 按原询问编号记录答案。
// 回调可以顺序无关地插入/删除任一位置；结束时维护的是最后访问的窗口。
// std::vector<int> ans(q.size()); int sum=0; mo(a,q,[&](int,int x){sum+=x;},
//     [&](int,int x){sum-=x;},[&](int id){ans[id]=sum;});
template <class T, class Add, class Remove, class Report>
void mo(const std::vector<T>& a, const std::vector<std::pair<int, int>>& q, Add add, Remove remove,
        Report report) {
    if (q.empty()) return;
    int n = static_cast<int>(a.size()), block = std::max(1, int(n / std::sqrt(q.size())));
    std::vector<int> ids(q.size());
    std::iota(ids.begin(), ids.end(), 0);
    for (auto [l, r] : q)
        range_index_detail::bounds(l, r, n);
    std::sort(ids.begin(), ids.end(), [&](int i, int j) {
        int x = q[i].first / block, y = q[j].first / block;
        if (x != y) return x < y;
        return (x & 1) ? q[i].second > q[j].second : q[i].second < q[j].second;
    });
    auto insert = [&](int i) {
        add(i, a[i]);
    };
    auto erase = [&](int i) {
        remove(i, a[i]);
    };
    int left = 0, right = 0;
    for (int id : ids) {
        range_index_detail::move_window(left, right, q[id].first, q[id].second + 1, insert, erase);
        report(id);
    }
}

// 带单点赋值的莫队。updates[t]={下标,新值}，询问 {l,r,t} 看前 t 次修改后的序列。
// 例：mo_updates(a,{{1,7}},{{0,2,0},{0,2,1}},add,remove,report);
template <class T, class Add, class Remove, class Report>
void mo_updates(std::vector<T> a, std::vector<std::pair<int, T>> updates,
                const std::vector<std::array<int, 3>>& q, Add add, Remove remove, Report report) {
    int n = static_cast<int>(a.size()), block = std::max(1, static_cast<int>(std::pow(n, 2.0 / 3)));
    std::vector<int> ids(q.size());
    std::iota(ids.begin(), ids.end(), 0);
    for (const auto& u : updates) {
        assert(0 <= u.first && u.first < n);
        (void)u;
    }
    for (auto [l, r, t] : q) {
        range_index_detail::bounds(l, r, n);
        assert(0 <= t && static_cast<std::size_t>(t) <= updates.size());
    }
    std::sort(ids.begin(), ids.end(), [&](int i, int j) {
        int x = q[i][0] / block, y = q[j][0] / block;
        if (x != y) return x < y;
        int u = q[i][1] < 0 ? -1 : q[i][1] / block, v = q[j][1] < 0 ? -1 : q[j][1] / block;
        if (u != v) return (x & 1) ? u > v : u < v;
        return ((x + u) & 1) ? q[i][2] > q[j][2] : q[i][2] < q[j][2];
    });
    int left = 0, right = 0, time = 0;
    auto insert = [&](int i) {
        add(i, std::as_const(a)[i]);
    };
    auto erase = [&](int i) {
        remove(i, std::as_const(a)[i]);
    };
    auto toggle = [&](int t) {
        auto& change = updates[t];
        int p = change.first;
        bool active = left <= p && p < right;
        if (active) erase(p);
        T old = std::move(a[p]);
        a[p] = std::move(change.second);
        change.second = std::move(old);
        if (active) insert(p);
    };
    for (int id : ids) {
        auto [l, r, t] = q[id];
        while (time < t)
            toggle(time++);
        while (time > t)
            toggle(--time);
        range_index_detail::move_window(left, right, l, r + 1, insert, erase);
        report(id);
    }
}
} // namespace seq
} // namespace cp

namespace cp {
template <class T>
template <class Op>
auto Sequence<T>::build_st(Op op) const {
    return seq::build_st(a, std::move(op));
}

template <class T>
auto Sequence<T>::build_fenwick() const {
    return seq::build_fenwick(a);
}

template <class T>
template <class Op>
auto Sequence<T>::build_segtree(Op op, T identity) const {
    return seq::build_segtree(a, std::move(op), std::move(identity));
}

template <class T>
template <class Tag>
auto Sequence<T>::build_lazy_segtree() const {
    return seq::build_lazy_segtree<T, Tag>(a);
}

template <class T>
template <class Info, class Tag>
auto Sequence<T>::build_lazy_segtree() const {
    return seq::build_lazy_segtree<Info, Tag>(a);
}

template <class T>
auto Sequence<T>::build_persistent_segtree() const {
    return seq::build_persistent_segtree(a);
}

template <class T>
auto Sequence<T>::build_wavelet_matrix() const {
    return seq::build_wavelet_matrix(a);
}

template <class T>
template <class Add, class Remove, class Report>
void Sequence<T>::mo_query(const std::vector<std::pair<int, int>>& qs, Add add, Remove remove,
                           Report report) const {
    seq::mo(a, qs, add, remove, report);
}

template <class T>
template <class Add, class Remove, class Report>
void Sequence<T>::mo_query(const std::vector<std::pair<int, T>>& updates,
                           const std::vector<std::array<int, 3>>& qs, Add add, Remove remove,
                           Report report) const {
    seq::mo_updates(a, updates, qs, add, remove, report);
}

template <class T>
auto Sequence<T>::build_range_fenwick() const {
    return RangeFenwick<T>(a);
}
} // namespace cp
