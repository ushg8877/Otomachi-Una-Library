#pragma once
#include "seq-base.hpp"

namespace cp::seq {
// 无符号 64 位异或线性基。始终消去其他向量中的主元，按主元从低到高即可数位选解。
// insert/contains/max_xor/kth 均为 O(64)，kth 从 0 编号，含空集的 0，异或值去重。
// 例：cp::seq::XorBasis b; b.insert(3); b.insert(5); // *b.kth(2)==5, b.max_xor()==6
class XorBasis {
    using U = std::uint64_t;
    std::array<U, 64> pivot_{};
    int rank_ = 0;

public:
    int rank() const { return rank_; }

    U reduce(U x) const {
        for (int i = 63; i >= 0; --i)
            if ((x >> i) & 1) x ^= pivot_[i];
        return x;
    }

    bool contains(U x) const { return !reduce(x); }

    bool insert(U x) {
        x = reduce(x);
        if (!x) return false;
        int lead = 63 - __builtin_clzll(x);
        for (int i = lead + 1; i < 64; ++i)
            if ((pivot_[i] >> lead) & 1) pivot_[i] ^= x;
        pivot_[lead] = x;
        ++rank_;
        return true;
    }

    // b.merge(other) 后表示两个线性空间的和，至多插入 64 个向量。
    void merge(const XorBasis& other) {
        for (auto x : other.pivot_)
            if (x) insert(x);
    }

    U max_xor(U start = 0) const {
        for (int i = 63; i >= 0; --i)
            start = std::max(start, start ^ pivot_[i]);
        return start;
    }

    std::optional<U> kth(U k) const {
        if (rank_ < 64 && k >= (U(1) << rank_)) return std::nullopt;
        U x = 0;
        for (int i = 0; i < 64; ++i)
            if (pivot_[i]) {
                if (k & 1) x ^= pivot_[i];
                k >>= 1;
            }
        return x;
    }
};

// auto b=cp::seq::xor_basis(std::vector<unsigned>{3,5,6}); // b.rank()==2
// 输入按 static_cast<uint64_t> 转换，有符号负数视为其模 2^64 的值。
template <class A>
XorBasis xor_basis(const A& a) {
    using T = typename A::value_type;
    static_assert(std::is_integral_v<T> && sizeof(T) <= 8, "at most 64-bit integers required");
    XorBasis b;
    for (auto x : a)
        b.insert(static_cast<std::uint64_t>(x));
    return b;
}

// 从不同下标选两项，最大化无符号异或值；不足两项为 nullopt。
// 边查询边插入压缩 01-Trie，每个分叉只存发生变化的位。O(64n) 时间、O(n) 空间。
// 查询时优先走相反位；压缩掉的公共位对当前子树内所有选项贡献相同。元素转换同 xor_basis。
// auto ans=cp::seq::max_xor_pair(std::vector<unsigned>{3,5,6}); // *ans==6
template <class A>
std::optional<std::uint64_t> max_xor_pair(const A& a) {
    using T = typename A::value_type;
    static_assert(std::is_integral_v<T> && sizeof(T) <= 8, "at most 64-bit integers required");
    if (a.size() < 2) return std::nullopt;

    struct Node {
        int bit;
        std::array<std::size_t, 2> child;
        std::uint64_t value;
    };

    auto digit = [](std::uint64_t x, int bit) {
        return unsigned((x >> bit) & 1);
    };
    std::vector<Node> trie{{-1, {}, static_cast<std::uint64_t>(a[0])}};
    std::size_t root = 0;
    std::uint64_t best = 0;
    for (std::size_t i = 1; i < a.size(); ++i) {
        auto x = static_cast<std::uint64_t>(a[i]);
        auto leaf = [&](bool opposite) {
            auto u = root;
            while (trie[u].bit >= 0)
                u = trie[u].child[digit(x, trie[u].bit) ^ unsigned(opposite)];
            return u;
        };
        best = std::max(best, x ^ trie[leaf(true)].value);
        auto diff = x ^ trie[leaf(false)].value;
        if (!diff) continue; // 重复值已经参与了本次查询
        int bit = 63 - __builtin_clzll(diff);
        // 在按位数递减的搜索路上，将新分叉插在第一个低于 bit 的节点之前。
        auto u = root, parent = root;
        unsigned side = 0;
        while (trie[u].bit > bit) {
            parent = u;
            side = digit(x, trie[u].bit);
            u = trie[u].child[side];
        }
        auto new_leaf = trie.size();
        trie.push_back({-1, {}, x});
        Node split{bit, {}, 0};
        unsigned branch = digit(x, bit);
        split.child[branch] = new_leaf;
        split.child[branch ^ 1] = u;
        auto id = trie.size();
        trie.push_back(split);
        if (u == root)
            root = id;
        else
            trie[parent].child[side] = id;
    }
    return best;
}

namespace bit_detail {
inline int dimensions(std::size_t n) {
    if (!n || (n & (n - 1))) throw std::invalid_argument("array length must be a positive power of two");
    int k = 0;
    for (; n > 1; n >>= 1)
        ++k;
    return k;
}

template <class T, class Op>
void transform(std::vector<T>& a, Op op) {
    for (std::size_t bit = 1; bit < a.size(); bit *= 2)
        for (std::size_t base = 0; base < a.size(); base += bit * 2)
            for (std::size_t j = base; j < base + bit; ++j)
                a[j + bit] = op(a[j + bit], a[j]);
}
} // namespace bit_detail

// 返回每个 mask 的全部子集之和。T 支持交换结合的 +。长度 2^k，O(k 2^k)。
// auto sums=cp::seq::sos_dp(std::vector<int>{1,2,3,4}); // {1,3,4,10}
template <class T>
std::vector<T> sos_dp(std::vector<T> a) {
    bit_detail::dimensions(a.size());
    bit_detail::transform(a, [](const T& x, const T& y) { return x + y; });
    return a;
}

// 子集 Möbius 反演，inverse_sos(sos_dp(a)) == a。
template <class T>
std::vector<T> inverse_sos(std::vector<T> a) {
    bit_detail::dimensions(a.size());
    bit_detail::transform(a, [](const T& x, const T& y) { return x - y; });
    return a;
}

// 子集卷积 c[S]=sum_{A subset S} a[A]*b[S\A]。要求环运算 T{}、+、-、*。
// 两输入等长 2^k。按基数分层做 zeta/mobius，O(k^2 2^k) 时间、O(k 2^k) 空间。
// auto c=cp::seq::subset_convolution(std::vector<int>{1,2},std::vector<int>{3,4}); // {3,10}
template <class T>
std::vector<T> subset_convolution(const std::vector<T>& a, const std::vector<T>& b) {
    if (a.size() != b.size()) throw std::invalid_argument("subset arrays must have equal length");
    std::size_t n = a.size();
    int k = bit_detail::dimensions(n);
    std::vector<std::vector<T>> fa(k + 1, std::vector<T>(n)), fb(k + 1, std::vector<T>(n));
    std::vector<unsigned char> count(n);
    for (std::size_t s = 0; s < n; ++s) {
        if (s) count[s] = count[s >> 1] + int(s & 1);
        fa[count[s]][s] = a[s];
        fb[count[s]][s] = b[s];
    }
    auto add = [](const T& x, const T& y) {
        return x + y;
    };
    for (int i = 0; i <= k; ++i) {
        bit_detail::transform(fa[i], add);
        bit_detail::transform(fb[i], add);
    }
    std::vector<T> row(n), result(n);
    for (int size = 0; size <= k; ++size) {
        std::fill(row.begin(), row.end(), T{});
        for (int i = 0; i <= size; ++i)
            for (std::size_t s = 0; s < n; ++s)
                row[s] = row[s] + fa[i][s] * fb[size - i][s];
        bit_detail::transform(row, [](const T& x, const T& y) { return x - y; });
        for (std::size_t s = 0; s < n; ++s)
            if (count[s] == size) result[s] = row[s];
    }
    return result;
}
} // namespace cp::seq

namespace cp {
template <class T>
auto Sequence<T>::xor_basis() const {
    return seq::xor_basis(a);
}

template <class T>
auto Sequence<T>::max_xor_pair() const {
    return seq::max_xor_pair(a);
}

template <class T>
auto Sequence<T>::sos_dp() const {
    return seq::sos_dp(a);
}

template <class T>
auto Sequence<T>::subset_convolution(const Sequence& b) const {
    return seq::subset_convolution(a, b.a);
}

template <class T>
auto Sequence<T>::inverse_sos() const {
    return seq::inverse_sos(a);
}
} // namespace cp
