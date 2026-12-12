#pragma once
#include "seq-base.hpp"

namespace cp::seq {

template <class T>
struct Subsequence {
    int length;
    std::vector<int> indices;
    std::vector<T> values;
};

namespace dp_detail {
template <class A, class Before>
auto monotone(const A& a, bool strict, Before before) {
    using T = typename A::value_type;
    std::vector<int> tails, prev(a.size(), -1);
    for (int i = 0; i < (int)a.size(); ++i) {
        int lo = 0, hi = (int)tails.size();
        while (lo < hi) {
            int mid = lo + (hi - lo) / 2;
            bool can_append = strict ? before(a[tails[mid]], a[i]) : !before(a[i], a[tails[mid]]);
            if (can_append)
                lo = mid + 1;
            else
                hi = mid;
        }
        if (lo) prev[i] = tails[lo - 1];
        if (lo == (int)tails.size())
            tails.push_back(i);
        else
            tails[lo] = i;
    }
    Subsequence<T> result{(int)tails.size(), {}, {}};
    result.indices.reserve(tails.size());
    result.values.reserve(tails.size());
    for (int i = tails.empty() ? -1 : tails.back(); i >= 0; i = prev[i])
        result.indices.push_back(i);
    std::reverse(result.indices.begin(), result.indices.end());
    for (int i : result.indices)
        result.values.push_back(a[i]);
    return result;
}
} // namespace dp_detail

// O(n log n) 时间，O(n) 空间。strict=false 允许相邻项相等。返回下标和值均可直接使用。
// auto s=cp::seq::lis(std::vector<int>{2,1,1,3},false); // values={1,1,3}
template <class A>
auto lis(const A& a, bool strict = true) {
    return dp_detail::monotone(a, strict, std::less<>{});
}

// auto s=cp::seq::lds(std::vector<int>{3,3,1},true); // length=2
template <class A>
auto lds(const A& a, bool strict = true) {
    return dp_detail::monotone(a, strict, [](const auto& x, const auto& y) { return y < x; });
}

template <class T>
struct CommonSubsequence {
    int length = 0;
    std::vector<int> left, right;
    std::vector<T> values;
};

namespace dp_detail {
// Hirschberg：每层从长度 DP 求切分点，左右子问题顺次恢复各自的见证。
template <class A, class B>
std::vector<int> lcs_row(const A& a, int al, int ar, const B& b, int bl, int br, bool rev) {
    int m = br - bl;
    std::vector<int> row(m + 1);
    for (int i = 0; i < ar - al; ++i) {
        int diag = 0, ai = rev ? ar - 1 - i : al + i;
        for (int j = 1; j <= m; ++j) {
            int old = row[j], bj = rev ? br - j : bl + j - 1;
            if (a[ai] == b[bj])
                row[j] = diag + 1;
            else
                row[j] = std::max(row[j], row[j - 1]);
            diag = old;
        }
    }
    return row;
}

template <class A, class B, class Emit>
void lcs_recover(const A& a, int al, int ar, const B& b, int bl, int br, Emit& emit) {
    if (al == ar || bl == br) return;
    if (ar - al == 1) {
        for (int j = bl; j < br; ++j)
            if (a[al] == b[j]) {
                emit(al, j);
                break;
            }
        return;
    }
    int mid = al + (ar - al) / 2, split = 0, m = br - bl;
    {
        auto f = lcs_row(a, al, mid, b, bl, br, false), g = lcs_row(a, mid, ar, b, bl, br, true);
        for (int j = 1; j <= m; ++j)
            if (f[j] + g[m - j] > f[split] + g[m - split]) split = j;
    }
    lcs_recover(a, al, mid, b, bl, bl + split, emit);
    lcs_recover(a, mid, ar, b, bl + split, br, emit);
}
} // namespace dp_detail

// O(nm) 时间，工作数组 O(min(n,m))，递归深度 O(log(max(n,m)+1))。
// auto s=cp::seq::lcs(std::string("abc"),std::string("ac")); // left={0,2}, right={0,1}
template <class A, class B>
auto lcs(const A& a, const B& b) {
    CommonSubsequence<typename A::value_type> r;
    auto emit = [&](int i, int j) {
        r.left.push_back(i);
        r.right.push_back(j);
        r.values.push_back(a[i]);
    };
    int n = int(a.size()), m = int(b.size()), start = 0;
    while (start < std::min(n, m) && a[start] == b[start]) {
        emit(start, start);
        ++start;
    }
    while (n > start && m > start && a[n - 1] == b[m - 1]) {
        --n;
        --m;
    }
    if (n >= m)
        dp_detail::lcs_recover(a, start, n, b, start, m, emit);
    else {
        auto swapped = [&](int j, int i) {
            emit(i, j);
        };
        dp_detail::lcs_recover(b, start, m, a, start, n, swapped);
    }
    for (; n < int(a.size()); ++n, ++m)
        emit(n, m);
    r.length = (int)r.left.size();
    return r;
}

// 带限编辑距离。若答案超过 limit，返回 limit+1。只转移 |i-j|<=limit 的带状区域。
// O(n min(m+1,2*limit+1)) 时间，O(min(m+1,2*limit+1)) 空间，n>=m。
// cp::Sequence<char>("abc").edit_distance(cp::Sequence<char>("xyz"),1) == 2。
template <class A, class B>
int edit_distance(const A& a, const B& b, int limit) {
    if (limit < 0) throw std::invalid_argument("negative edit limit");
    if (a.size() < b.size()) return edit_distance(b, a, limit);
    int n = int(a.size()), m = int(b.size()), start = 0;
    if (n - m > limit) return limit + 1;
    while (start < m && a[start] == b[start])
        ++start;
    while (m > start && a[n - 1] == b[m - 1]) {
        --n;
        --m;
    }
    if (m == start) return n - m;
    n -= start;
    m -= start;
    limit = std::min(n, limit);
    const int inf = limit + 1;
    const int width = int(std::min<long long>(m + 1LL, 2LL * limit + 1));
    std::vector<int> prev(width), cur(width);
    std::iota(prev.begin(), prev.end(), 0);
    int left = 0, right = std::min(m, limit);
    for (int i = 1; i <= n; ++i) {
        int lo = std::max(0, i - limit), hi = int(std::min<long long>(m, 1LL * i + limit));
        int best = inf;
        for (int j = lo; j <= hi; ++j) {
            int cost = inf;
            if (j <= right) cost = std::min(cost, prev[j - left] + 1);
            if (j > lo) cost = std::min(cost, cur[j - lo - 1] + 1);
            if (j > left)
                cost = std::min(cost, prev[j - left - 1] + int(!(a[start + i - 1] == b[start + j - 1])));
            cur[j - lo] = cost;
            best = std::min(best, cost);
        }
        if (best > limit) return inf;
        left = lo;
        right = hi;
        prev.swap(cur);
    }
    return prev[m - left];
}

// 无阈值时只保留一行，剥离公共前后缀。O(nm) 时间、O(min(n,m)) 空间。
template <class A, class B>
int edit_distance(const A& a, const B& b) {
    if (a.size() < b.size()) return edit_distance(b, a);
    int n = int(a.size()), m = int(b.size()), start = 0;
    while (start < m && a[start] == b[start])
        ++start;
    while (m > start && a[n - 1] == b[m - 1]) {
        --n;
        --m;
    }
    if (m == start) return n - m;
    std::vector<int> row(m - start + 1);
    std::iota(row.begin(), row.end(), 0);
    for (int i = start; i < n; ++i) {
        int diag = row[0];
        row[0] = i - start + 1;
        for (int j = 1; j <= m - start; ++j) {
            int old = row[j];
            row[j] = a[i] == b[start + j - 1] ? diag : 1 + std::min({old, row[j - 1], diag});
            diag = old;
        }
    }
    return row.back();
}

struct CartesianTree {
    int root = -1;
    std::vector<int> parent, left, right;
};

// O(n) 笛卡尔树，中序即原下标。相等时靠左的元素优先作祖先，空指针/空树为 -1。
// auto t=cp::seq::cartesian_tree(std::vector<int>{4,1,3}); // root=1
template <class A>
CartesianTree cartesian_tree(const A& a, bool is_min = true) {
    int n = (int)a.size();
    std::vector<int> stack;
    CartesianTree t{-1, std::vector<int>(n, -1), std::vector<int>(n, -1), std::vector<int>(n, -1)};
    for (int i = 0; i < n; ++i) {
        int last = -1;
        while (!stack.empty() && (is_min ? a[i] < a[stack.back()] : a[stack.back()] < a[i])) {
            last = stack.back();
            stack.pop_back();
        }
        if (!stack.empty()) {
            t.parent[i] = stack.back();
            t.right[stack.back()] = i;
        }
        if (last >= 0) {
            t.left[i] = last;
            t.parent[last] = i;
        }
        stack.push_back(i);
    }
    if (n) t.root = stack.front();
    return t;
}

// 三维偏序。每点可用 array<T,3> 或 tuple<X,Y,Z>，返回原顺序每个点 i 的答案。
// 统计 j != i 且 xyz 三维都 <= 点 i 的点数，重复点按各自下标互相贡献。
// O(n log^2 n) 时间、O(n) 空间。例：{{1,1,1},{1,1,1},{2,2,2}} 对应 {1,1,2}。
template <class A>
std::vector<long long> build_cdq_pairs(const A& points) {
    int n = (int)points.size();
    if (!n) return {};
    std::vector<int> sorted(n);
    std::iota(sorted.begin(), sorted.end(), 0);
    auto key = [&](int i) {
        const auto& p = points[i];
        return std::tie(std::get<0>(p), std::get<1>(p), std::get<2>(p));
    };
    std::sort(sorted.begin(), sorted.end(), [&](int i, int j) { return key(i) < key(j); });

    struct Block {
        int first, count, z;
        long long ans;
    };

    std::vector<Block> blocks;
    using Z = std::decay_t<decltype(std::get<2>(points[0]))>;
    std::vector<Z> zs;
    for (int l = 0; l < n;) {
        int r = l + 1;
        while (r < n && !(key(sorted[l]) < key(sorted[r])))
            ++r;
        blocks.push_back({l, r - l, 0, r - l - 1});
        zs.push_back(std::get<2>(points[sorted[l]]));
        l = r;
    }
    int size = (int)blocks.size();
    std::sort(zs.begin(), zs.end());
    zs.erase(
        std::unique(zs.begin(), zs.end(), [](const auto& x, const auto& y) { return !(x < y) && !(y < x); }),
        zs.end());
    for (auto& b : blocks) {
        const auto& z = std::get<2>(points[sorted[b.first]]);
        b.z = (int)(std::lower_bound(zs.begin(), zs.end(), z) - zs.begin()) + 1;
    }
    auto y = [&](int id) -> decltype(auto) {
        return std::get<1>(points[sorted[blocks[id].first]]);
    };
    std::vector<long long> bit(zs.size() + 1);
    auto add = [&](int z, long long v) {
        for (int i = z; i <= int(zs.size()); i += i & -i)
            bit[i] += v;
    };
    auto sum = [&](int z) {
        long long s = 0;
        for (int i = z; i; i -= i & -i)
            s += bit[i];
        return s;
    };
    std::vector<int> order(size), tmp(size);
    std::iota(order.begin(), order.end(), 0);
    auto solve = [&](auto&& self, int l, int r) -> void {
        if (r - l <= 1) return;
        int mid = l + (r - l) / 2;
        self(self, l, mid);
        self(self, mid, r);
        int p = l;
        for (int j = mid; j < r; ++j) {
            while (p < mid && !(y(order[j]) < y(order[p]))) {
                auto& b = blocks[order[p++]];
                add(b.z, b.count);
            }
            auto& b = blocks[order[j]];
            b.ans += sum(b.z);
        }
        for (int i = l; i < p; ++i) {
            auto& b = blocks[order[i]];
            add(b.z, -b.count);
        }
        std::merge(order.begin() + l, order.begin() + mid, order.begin() + mid, order.begin() + r,
                   tmp.begin() + l, [&](int a, int b) { return y(a) < y(b); });
        std::copy(tmp.begin() + l, tmp.begin() + r, order.begin() + l);
    };
    solve(solve, 0, size);
    std::vector<long long> res(n);
    for (const auto& b : blocks)
        for (int j = 0; j < b.count; ++j)
            res[sorted[b.first + j]] = b.ans;
    return res;
}
} // namespace cp::seq

namespace cp {
template <class T>
auto Sequence<T>::lis(bool strict) const {
    return seq::lis(a, strict);
}

template <class T>
auto Sequence<T>::lds(bool strict) const {
    return seq::lds(a, strict);
}

template <class T>
auto Sequence<T>::lcs(const Sequence& b) const {
    return seq::lcs(a, b.a);
}

template <class T>
auto Sequence<T>::edit_distance(const Sequence& b) const {
    return seq::edit_distance(a, b.a);
}

template <class T>
auto Sequence<T>::cartesian_tree(bool is_min) const {
    return seq::cartesian_tree(a, is_min);
}

template <class T>
auto Sequence<T>::build_cdq_pairs() const {
    return seq::build_cdq_pairs(a);
}

template <class T>
int Sequence<T>::edit_distance(const Sequence& b, int limit) const {
    return seq::edit_distance(a, b.a, limit);
}
} // namespace cp
