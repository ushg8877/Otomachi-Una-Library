#pragma once
#include "algebra.hpp"

namespace cp {
// 阿贝尔群的静态前缀和。Group{} 为单位元；prefix(-1) 和空区间均返回单位元。
// cp::PrefixSum<int> ps(std::vector<int>{4,-1,3}); int s=ps.query(1,2); // 2
template <class Group>
class PrefixSum {
    std::vector<Group> sums;

public:
    explicit PrefixSum(const std::vector<Group>& data = {}) : sums(data.size() + 1) {
        assert(data.size() <= INT_MAX);
        for (std::size_t i = 0; i < data.size(); ++i)
            sums[i + 1] = group_add(sums[i], data[i]);
    }

    int size() const { return static_cast<int>(sums.size() - 1); }

    Group prefix(int r) const {
        assert(-1 <= r && r < size());
        return sums[r + 1];
    }

    Group query(int l, int r) const {
        assert(0 <= l && l <= size() && l - 1 <= r && r < size());
        return group_sub(sums[r + 1], sums[l]);
    }
};

// 阿贝尔群的树状数组。O(n) 建树；单点加、闭区间查询及区间内谓词二分均 O(log n)。
// cp::Fenwick<int> fw(std::vector<int>{2,1,3}); fw.add(1,2);
// int i=fw.find_last(0,2,[](int suffix){return suffix>=5;}); // 1，后缀和为 6
template <class Group>
class Fenwick {
    std::vector<Group> tree;

    static std::size_t lowbit(std::size_t i) { return i & -i; }

    Group prefix_count(std::size_t k) const {
        Group s{};
        for (; k; k -= lowbit(k))
            group_accumulate(s, tree[k]);
        return s;
    }

    // 返回最大的合格前缀长度。调用方保证 accept 在 [1,limit] 上先真后假。
    template <class Accept>
    int lift(int limit, Accept accept) const {
        std::size_t hi = static_cast<std::size_t>(limit), step = 1, k = 0;
        while (step <= hi / 2)
            step *= 2;
        Group prefix{};
        for (; step; step /= 2) {
            std::size_t j = k + step;
            if (j > hi) continue;
            Group next = group_add(prefix, tree[j]);
            if (accept(static_cast<int>(j), next)) {
                k = j;
                prefix = std::move(next);
            }
        }
        return static_cast<int>(k);
    }

    void check(int l, int r) const {
        assert(0 <= l && l <= size() && l - 1 <= r && r < size());
        (void)l;
        (void)r;
    }

public:
    explicit Fenwick(int n = 0) {
        assert(n >= 0);
        tree.resize(static_cast<std::size_t>(n) + 1);
    }

    template <class Leaf>
    Fenwick(int n, Leaf&& leaf) : Fenwick(n) {
        for (std::size_t i = 1; i < tree.size(); ++i) {
            const Group& value = leaf(int(i - 1));
            group_accumulate(tree[i], value);
            std::size_t parent = i + lowbit(i);
            if (parent < tree.size()) group_accumulate(tree[parent], tree[i]);
        }
    }

    explicit Fenwick(const std::vector<Group>& data)
        : Fenwick(int(data.size()), [&](int i) -> decltype(auto) { return data[i]; }) {}

    int size() const { return static_cast<int>(tree.size() - 1); }

    void add(int p, const Group& delta) {
        assert(0 <= p && p < size());
        for (std::size_t i = static_cast<std::size_t>(p) + 1; i < tree.size(); i += lowbit(i))
            group_accumulate(tree[i], delta);
    }

    Group prefix(int r) const {
        assert(-1 <= r && r < size());
        return prefix_count(r + 1);
    }

    Group query(int l, int r) const {
        check(l, r);
        // 两个前缀在树上的公共祖先全部抵消，短区间可以提前停下。
        std::size_t left_end = l, right_end = r + 1;
        Group left{}, right{};
        while (right_end > left_end) {
            group_accumulate(right, tree[right_end]);
            right_end -= lowbit(right_end);
        }
        while (left_end > right_end) {
            group_accumulate(left, tree[left_end]);
            left_end -= lowbit(left_end);
        }
        return group_sub(right, left);
    }

    // 与 SegTree 相同，pred 沿查询方向扩展时只能由假变真，搜索失败返回 -1。
    template <class Pred>
    int find_first(int l, int r, Pred&& pred) const {
        check(l, r);
        if (l > r) return -1;
        Group before = prefix_count(l);
        int skipped =
            lift(r + 1, [&](int k, const Group& s) { return k <= l || !pred(group_sub(s, before)); });
        return skipped <= r ? skipped : -1;
    }

    template <class Pred>
    int find_last(int l, int r, Pred&& pred) const {
        check(l, r);
        if (l > r) return -1;
        Group end = prefix_count(r + 1);
        if (!pred(group_sub(end, prefix_count(l)))) return -1;
        return lift(r, [&](int k, const Group& s) { return k <= l || pred(group_sub(end, s)); });
    }
};

// 闭区间加、区间和。Scale(x,k) 表示 k 个 x 相加，默认使用 x*k。
// cp::RangeFenwick<long long> f(5); f.add(1,3,2); f.query(2,4)==4。
// 维护差分 d 及其一阶矩 i*d[i]，查询前缀时做两次树状数组查询。建表 O(n)。
template <class Group, class Scale = std::multiplies<>>
class RangeFenwick {
    Scale scale;
    Fenwick<Group> delta, weighted;

    void change(int i, const Group& x) {
        delta.add(i, x);
        weighted.add(i, scale(x, i));
    }

public:
    explicit RangeFenwick(int n = 0, Scale op = {}) : scale(std::move(op)), delta(n), weighted(n) {}

    explicit RangeFenwick(const std::vector<Group>& a, Scale op = {})
        : scale(std::move(op)),
          delta(int(a.size()), [&](int i) { return i ? group_sub(a[i], a[i - 1]) : a[i]; }),
          weighted(int(a.size()), [&](int i) { return i ? scale(group_sub(a[i], a[i - 1]), i) : Group{}; }) {}

    int size() const { return delta.size(); }

    void add(int l, int r, const Group& x) {
        assert(0 <= l && l <= size() && l - 1 <= r && r < size());
        if (l > r) return;
        change(l, x);
        if (r + 1 < size()) change(r + 1, group_sub(Group{}, x));
    }

    Group get(int i) const {
        assert(0 <= i && i < size());
        return delta.prefix(i);
    }

    Group prefix(int r) const {
        // d[i] 贡献给 a[i..r] 的每一项，故贡献次数为 (r+1)-i。
        return group_sub(scale(delta.prefix(r), r + 1), weighted.prefix(r));
    }

    Group query(int l, int r) const {
        assert(0 <= l && l <= size() && l - 1 <= r && r < size());
        return group_sub(prefix(r), prefix(l - 1));
    }
};
} // namespace cp
