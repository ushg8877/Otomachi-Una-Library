#pragma once

namespace cp {
namespace range_detail {
// 内部统一用满二叉树；实际数组之外的叶子为单位元。
template <class Info, class Op = std::plus<Info>>
class RangeStorage {
protected:
    int n;
    Op combine;
    Info identity;
    std::size_t base = 1;
    std::vector<Info> a;

    explicit RangeStorage(int size, Op op = Op{}, Info e = Info{})
        : n(size), combine(std::move(op)), identity(std::move(e)) {
        assert(size >= 0);
        while (base < static_cast<std::size_t>(n))
            base *= 2;
        a.assign(2 * base, identity);
    }

    explicit RangeStorage(const std::vector<Info>& data, Op op = Op{}, Info e = Info{})
        : RangeStorage(static_cast<int>(data.size()), std::move(op), std::move(e)) {
        assert(data.size() <= INT_MAX);
        std::copy(data.begin(), data.end(), a.begin() + base);
        for (std::size_t i = base - 1; i > 0; --i)
            pull(i);
    }

    void pull(std::size_t i) { a[i] = combine(a[2 * i], a[2 * i + 1]); }

    template <class Leaf>
    void build(Leaf&& leaf) {
        for (int i = 0; i < n; ++i)
            a[base + i] = leaf(i);
        for (std::size_t i = base - 1; i > 0; --i)
            pull(i);
    }

    void assign_leaf(int pos, const Info& x) {
        assert(0 <= pos && pos < n);
        std::size_t i = base + pos;
        a[i] = x;
        while (i > 1) {
            i /= 2;
            pull(i);
        }
    }

    void check(int l, int r) const {
        assert(0 <= l && l <= n && l - 1 <= r && r < n);
        (void)l;
        (void)r;
    }

    Info fold(int l, int r) const {
        Info left = identity, right = identity;
        for (std::size_t i = base + l, j = base + l + (r - l + 1); i < j; i /= 2, j /= 2) {
            if (i & 1) left = combine(left, a[i++]);
            if (j & 1) right = combine(a[--j], right);
        }
        return combine(left, right);
    }

    // 整块加入仍不满足时跳过该块；第一次整块满足时向下找到边界。
    template <bool FromRight, class Pred, class Push>
    int search(int l, int r, Pred& pred, Push push) const {
        check(l, r);
        if (l > r) return -1;
        Info acc = identity;
        const auto first = static_cast<std::size_t>(l), last = static_cast<std::size_t>(r);
        auto visit = [&](auto&& self, std::size_t i, std::size_t lo, std::size_t hi) -> int {
            if (hi < first || last < lo) return -1;
            if (first <= lo && hi <= last) {
                Info next = FromRight ? combine(a[i], acc) : combine(acc, a[i]);
                if (!pred(std::as_const(next))) {
                    acc = std::move(next);
                    return -1;
                }
                if (lo == hi) return static_cast<int>(lo);
            }
            push(i);
            std::size_t mid = lo + (hi - lo) / 2;
            if constexpr (FromRight) {
                int pos = self(self, 2 * i + 1, mid + 1, hi);
                return pos >= 0 ? pos : self(self, 2 * i, lo, mid);
            } else {
                int pos = self(self, 2 * i, lo, mid);
                return pos >= 0 ? pos : self(self, 2 * i + 1, mid + 1, hi);
            }
        };
        return visit(visit, 1, 0, base - 1);
    }
};
} // namespace range_detail

// 闭区间 [l,r]，空区间 [l,l-1]。Info{} 为单位元，a+b 按从左到右合并。
// 建树 O(n)，单点赋值、区间查询、二分 O(log n)。例：
// cp::SegTree<long long> st(std::vector<long long>{2,1,4});
// st.set(1,3);                     // 当前序列 2,3,4
// int i=st.find_first(0,2,[](long long sum){return sum>=5;}); // 1
template <class Info, class Op = std::plus<Info>>
class SegTree : private range_detail::RangeStorage<Info, Op> {
    using Base = range_detail::RangeStorage<Info, Op>;

public:
    explicit SegTree(int n = 0) : Base(n) {}

    template <class Leaf>
    SegTree(int n, Leaf&& leaf, Op op = Op{}, Info e = Info{}) : Base(n, std::move(op), std::move(e)) {
        this->build(leaf);
    }

    explicit SegTree(const std::vector<Info>& data) : Base(data) {}

    SegTree(const std::vector<Info>& data, Op op, Info e) : Base(data, std::move(op), std::move(e)) {}

    int size() const { return this->n; }

    Info all() const { return this->a[1]; }

    Info get(int p) const {
        assert(0 <= p && p < size());
        return this->a[this->base + p];
    }

    void set(int p, const Info& x) { this->assign_leaf(p, x); }

    Info query(int l, int r) const {
        this->check(l, r);
        return this->fold(l, r);
    }

    // find_first 用前缀 [l,i]，find_last 用后缀 [i,r]。区间延长时 pred 只能由假变真。
    // 无解返回 -1。pred 可以对空聚合为真；查找目标仍是非空前缀或后缀。
    template <class Pred>
    int find_first(int l, int r, Pred&& pred) const {
        return this->template search<false>(l, r, pred, [](std::size_t) {});
    }

    template <class Pred>
    int find_last(int l, int r, Pred&& pred) const {
        return this->template search<true>(l, r, pred, [](std::size_t) {});
    }
};

// Tag{} 表示不操作。old.apply(t) 表示依次执行 old、t；info.apply(t) 作用于整个聚合值。
// 建树 O(n)，set/apply/query/find_* 均 O(log n)，递归深度 O(log n)。
// 最小例（区间加、求和）：
// struct Add { long long d=0; void apply(const Add& t){ d+=t.d; } };
// struct Sum { long long s=0,len=0; Sum operator+(const Sum& b) const { return {s+b.s,len+b.len}; }
//              void apply(const Add& t){ s+=len*t.d; } };
// cp::LazySegTree<Sum,Add> st(std::vector<Sum>{{2,1},{3,1}});
// st.apply(0,1,Add{4}); auto sum=st.query(0,1).s; // 13
template <class Info, class Tag>
class LazySegTree : private range_detail::RangeStorage<Info> {
    using Base = range_detail::RangeStorage<Info>;
    std::vector<Tag> lazy;
    std::vector<unsigned char> pending;

    void attach(std::size_t i, const Tag& t) {
        this->a[i].apply(t);
        if (i < this->base) {
            lazy[i].apply(t);
            pending[i] = 1;
        }
    }

    void push(std::size_t i) {
        if (pending[i]) {
            attach(2 * i, lazy[i]);
            attach(2 * i + 1, lazy[i]);
            lazy[i] = Tag{};
            pending[i] = 0;
        }
    }

    void expose(int p) {
        std::size_t i = 1;
        for (std::size_t bit = this->base / 2; bit; bit /= 2) {
            push(i);
            i = 2 * i + ((static_cast<std::size_t>(p) & bit) != 0);
        }
    }

    void update(std::size_t i, std::size_t lo, std::size_t hi, std::size_t l, std::size_t r, const Tag& t) {
        if (l <= lo && hi <= r) {
            attach(i, t);
            return;
        }
        push(i);
        std::size_t mid = lo + (hi - lo) / 2;
        if (l <= mid) update(2 * i, lo, mid, l, r, t);
        if (r > mid) update(2 * i + 1, mid + 1, hi, l, r, t);
        this->pull(i);
    }

public:
    // 只传 n 时每个叶子为 Info{}；需要长度的应用应传入 len=1 的实际叶子。
    explicit LazySegTree(int n = 0) : Base(n), lazy(this->base), pending(this->base) {}

    // 例：LazySegTree<Sum,Add> t(n,[](int){return Sum{0,1};});
    template <class Leaf>
    LazySegTree(int n, Leaf&& leaf) : LazySegTree(n) {
        this->build(leaf);
    }

    explicit LazySegTree(const std::vector<Info>& data) : Base(data), lazy(this->base), pending(this->base) {}

    int size() const { return this->n; }

    Info all() const { return this->a[1]; }

    Info get(int p) {
        assert(0 <= p && p < size());
        expose(p);
        return this->a[this->base + p];
    }

    void set(int p, const Info& x) {
        assert(0 <= p && p < size());
        expose(p);
        this->assign_leaf(p, x);
    }

    void apply(int l, int r, const Tag& t) {
        this->check(l, r);
        if (l <= r) update(1, 0, this->base - 1, l, r, t);
    }

    Info query(int l, int r) {
        this->check(l, r);
        if (l > r) return Info{};
        if (l == 0 && r == size() - 1) return all();
        if (l == r) return get(l);
        expose(l);
        expose(r);
        return this->fold(l, r);
    }

    template <class Pred>
    int find_first(int l, int r, Pred&& pred) {
        return this->template search<false>(l, r, pred, [this](std::size_t i) { push(i); });
    }

    template <class Pred>
    int find_last(int l, int r, Pred&& pred) {
        return this->template search<true>(l, r, pred, [this](std::size_t i) { push(i); });
    }
};

// 分治 ST 表。每层预存左半的后缀和右半的前缀，支持任意含单位元的结合运算。
// O(n log n) 预处理和空间，O(1) 查询；支持单点和空区间。
// cp::SparseTable<int> st(std::vector<int>{2,3,5}); auto s=st.query(0,2); // 10
template <class Info, class Op = std::plus<Info>>
class SparseTable {
    std::vector<Info> values;
    std::vector<std::vector<Info>> folds;
    Op combine;
    std::optional<Info> identity;

public:
    explicit SparseTable(std::vector<Info> data = {}) : SparseTable(std::move(data), Op{}, Info{}) {}

    // 未给单位元时，仅允许查询非空区间，op 只需结合。
    SparseTable(std::vector<Info> data, Op op, std::optional<Info> e = std::nullopt)
        : values(std::move(data)), combine(std::move(op)), identity(std::move(e)) {
        assert(values.size() <= INT_MAX);
        const std::size_t n = values.size();
        for (std::size_t half = 1; half < n; half *= 2) {
            auto& row = folds.emplace_back(values);
            for (std::size_t lo = 0; lo + half < n; lo += 2 * half) {
                std::size_t mid = lo + half, hi = std::min(n, mid + half);
                for (std::size_t i = mid - 1; i > lo; --i)
                    row[i - 1] = combine(values[i - 1], row[i]);
                for (std::size_t i = mid + 1; i < hi; ++i)
                    row[i] = combine(row[i - 1], values[i]);
            }
        }
    }

    int size() const { return static_cast<int>(values.size()); }

    Info query(int l, int r) const {
        assert(0 <= l && l <= size() && l - 1 <= r && r < size());
        if (l > r) {
            if (!identity) throw std::invalid_argument("empty range requires an identity");
            return *identity;
        }
        if (l == r) return values[l];
        unsigned different = static_cast<unsigned>(l ^ r);
        int k = static_cast<int>(sizeof(unsigned) * CHAR_BIT) - 1 - __builtin_clz(different);
        return combine(folds[k][l], folds[k][r]);
    }
};
} // namespace cp
