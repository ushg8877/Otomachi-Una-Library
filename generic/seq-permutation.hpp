#pragma once
#include "seq-base.hpp"

namespace cp::seq {
// 置换的输入与输出值域均为 [off,off+n)，缺省 off=0。环按走向列点号，不重复起点。
// compose(a,b) 表示先执行 a，再执行 b。perm_pow 允许负指数（含 LLONG_MIN）。
template <class T>
std::vector<int> checked_perm(const std::vector<T>& a, int off) {
    auto p = normalize_perm(a, off);
    if (!p) throw std::invalid_argument("expected a permutation");
    return std::move(*p);
}

template <class T>
std::vector<int> inv_perm(const std::vector<T>& a, int off = 0) {
    auto p = checked_perm(a, off);
    std::vector<int> q(p.size());
    for (int i = 0; i < (int)p.size(); ++i)
        q[p[i]] = i + off;
    return q;
}

template <class T>
std::vector<int> compose(const std::vector<T>& a, const std::vector<T>& b, int off = 0) {
    if (a.size() != b.size()) throw std::invalid_argument("permutation size mismatch");
    auto p = checked_perm(a, off), q = checked_perm(b, off);
    for (int& x : p)
        x = q[x] + off;
    return p;
}

// 就地把访问过的后继置为 -1，平凡环也复用同一块缓冲区。
template <class T, class Visit>
void for_each_cycle(const std::vector<T>& a, int off, Visit&& visit) {
    auto p = checked_perm(a, off);
    std::vector<int> cycle;
    for (int i = 0; i < (int)p.size(); ++i)
        if (p[i] != -1) {
            cycle.clear();
            int u = i;
            while (p[u] != -1) {
                cycle.push_back(u + off);
                u = std::exchange(p[u], -1);
            }
            visit(std::as_const(cycle));
        }
}

template <class T>
std::vector<std::vector<int>> perm_cycles(const std::vector<T>& a, int off = 0) {
    std::vector<std::vector<int>> out;
    for_each_cycle(a, off, [&](const auto& c) { out.push_back(c); });
    return out;
}

template <class T>
std::vector<int> perm_pow(const std::vector<T>& a, long long k, int off = 0) {
    std::vector<int> res(a.size());
    for_each_cycle(a, off, [&](const auto& c) {
        int n = int(c.size()), j = int(k % n);
        if (j < 0) j += n;
        for (int x : c) {
            res[x - off] = c[j];
            if (++j == n) j = 0;
        }
    });
    return res;
}

template <class T>
int perm_sign(const std::vector<T>& a, int off = 0) {
    int sign = 1;
    for_each_cycle(a, off, [&](const auto& c) {
        if (c.size() % 2 == 0) sign = -sign;
    });
    return sign;
}

// 康托排名：升序 0-based。64 位能完整表示 0!..20! 的所有排名。
inline std::vector<unsigned long long> factorials(int n) {
    if (n < 0 || n > 20) throw std::out_of_range("64-bit Cantor rank requires 0 <= n <= 20");
    std::vector<unsigned long long> f(n + 1, 1);
    for (int i = 1; i <= n; ++i)
        f[i] = f[i - 1] * i;
    return f;
}

template <class T>
unsigned long long cantor_rank(const std::vector<T>& a, int off = 0) {
    int n = static_cast<int>(a.size());
    auto f = factorials(n);
    auto p = checked_perm(a, off);
    unsigned long long rank = 0, used = 0;
    for (int i = 0; i < n; ++i) {
        auto bit = 1ULL << p[i];
        rank += f[n - 1 - i] * (p[i] - __builtin_popcountll(used & (bit - 1)));
        used |= bit;
    }
    return rank;
}

inline std::vector<int> cantor_unrank(int n, unsigned long long k, int off = 0) {
    auto f = factorials(n);
    if (k >= f[n]) throw std::out_of_range("invalid permutation rank");
    if (static_cast<long long>(off) + n - 1 > std::numeric_limits<int>::max())
        throw std::out_of_range("permutation labels must fit int");
    std::vector<int> left(n), p;
    std::iota(left.begin(), left.end(), 0);
    for (int i = n; i > 0; --i) {
        int j = static_cast<int>(k / f[i - 1]);
        k %= f[i - 1];
        p.push_back(off + left[j]);
        left.erase(left.begin() + j);
    }
    return p;
}

// 按通常的“第 k 大”口径，k 从 1 开始，k=1 得到字典序最大的排列。
inline std::vector<int> cantor_unrank_largest(int n, unsigned long long k, int off = 0) {
    auto f = factorials(n);
    if (!k || k > f[n]) throw std::out_of_range("invalid descending permutation rank");
    return cantor_unrank(n, f[n] - k, off);
}
} // namespace cp::seq

namespace cp {
template <class T>
auto Sequence<T>::inv_perm(int off) const {
    return seq::inv_perm(a, off);
}

template <class T>
auto Sequence<T>::compose(const Sequence& b, int off) const {
    return seq::compose(a, b.a, off);
}

template <class T>
auto Sequence<T>::perm_cycles(int off) const {
    return seq::perm_cycles(a, off);
}

template <class T>
auto Sequence<T>::perm_pow(long long k, int off) const {
    return seq::perm_pow(a, k, off);
}

template <class T>
auto Sequence<T>::perm_sign(int off) const {
    return seq::perm_sign(a, off);
}

template <class T>
auto Sequence<T>::cantor_rank(int off) const {
    return seq::cantor_rank(a, off);
}

template <class T>
auto Sequence<T>::cantor_unrank(int n, unsigned long long k, int off) {
    return seq::cantor_unrank(n, k, off);
}

template <class T>
auto Sequence<T>::cantor_unrank_largest(int n, unsigned long long k, int off) {
    return seq::cantor_unrank_largest(n, k, off);
}
} // namespace cp
