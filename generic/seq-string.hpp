#pragma once
#include "seq-base.hpp"

namespace cp::seq {
// 字符也可以是任意可比较的序列元素。所有位置从 0 编号。
template <class S>
std::vector<int> kmp_pi(const S& s) {
    std::vector<int> p(s.size());
    for (int i = 1, j = 0; i < int(s.size()); ++i) {
        while (j && !(s[i] == s[j]))
            j = p[j - 1];
        if (s[i] == s[j]) ++j;
        p[i] = j;
    }
    return p;
}

// 最小正周期允许最后一段不完整。空串返回 0；整段重复另检查 size()%period。
template <class S>
int min_period(const S& s) {
    return s.empty() ? 0 : int(s.size()) - kmp_pi(s).back();
}

template <class S, class P>
std::vector<int> kmp_find(const S& s, const P& pattern) {
    std::vector<int> hits;
    if (pattern.empty()) {
        hits.resize(s.size() + 1);
        std::iota(hits.begin(), hits.end(), 0);
        return hits;
    }
    auto p = kmp_pi(pattern);
    for (int i = 0, j = 0; i < int(s.size()); ++i) {
        while (j && !(s[i] == pattern[j]))
            j = p[j - 1];
        if (s[i] == pattern[j]) ++j;
        if (j == int(p.size())) {
            hits.push_back(i + 1 - j);
            j = p[j - 1];
        }
    }
    return hits;
}

template <class S>
std::vector<int> z_func(const S& s) {
    int n = s.size();
    std::vector<int> z(n);
    if (n) z[0] = n;
    for (int i = 1, l = 0, r = 0; i < n; ++i) {
        if (i < r) z[i] = std::min(r - i, z[i - l]);
        while (i + z[i] < n && s[z[i]] == s[i + z[i]])
            ++z[i];
        if (i + z[i] > r) l = i, r = i + z[i];
    }
    return z;
}

struct Radii {
    std::vector<int> odd, even;
};

// odd[i]=k 对应 [i-k+1,i+k-1]，even[i]=k 对应 [i-k,i+k-1]。O(n)。
template <class S>
Radii manacher(const S& s) {
    const int n = s.size();
    Radii d{std::vector<int>(n), std::vector<int>(n)};
    for (int parity = 0; parity <= 1; ++parity) {
        auto& a = parity ? d.even : d.odd;
        for (int i = 0, l = 0, r = -1; i < n; ++i) {
            int k = i > r ? 1 - parity : std::min(a[l + (r - i) + parity], r - i + 1);
            while (i - k - parity >= 0 && i + k < n && s[i - k - parity] == s[i + k])
                ++k;
            a[i] = k;
            if (i + k - 1 > r) {
                l = i - k + 1 - parity;
                r = i + k - 1;
            }
        }
    }
    return d;
}

class DoubleHash {
    static constexpr std::array<unsigned, 2> mods{1000000007, 1000000009};
    static constexpr unsigned base = 911382323;
    using Pair = std::array<unsigned, 2>;
    std::vector<Pair> p_, h_;

public:
    template <class S, class Encode>
    DoubleHash(const S& s, Encode encode) : p_(s.size() + 1), h_(s.size() + 1) {
        p_[0] = {1, 1};
        for (std::size_t i = 0; i < s.size(); ++i) {
            std::uint64_t x = encode(s[i]); // 混合高低位；调用者可传自己的字符编码
            x += 0x9e3779b97f4a7c15ULL;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            x ^= x >> 31;
            for (int j = 0; j < 2; ++j) {
                p_[i + 1][j] = std::uint64_t(p_[i][j]) * base % mods[j];
                h_[i + 1][j] = (std::uint64_t(h_[i][j]) * base + x % mods[j] + 1) % mods[j];
            }
        }
    }

    int size() const { return int(h_.size()) - 1; }

    // 闭区间；get(l,l-1) 为空串。比较结果有哈希碰撞可能。
    Pair get(int l, int r) const {
        assert(0 <= l && l <= r + 1 && r < size());
        Pair ans{};
        for (int j = 0; j < 2; ++j) {
            unsigned cut = std::uint64_t(h_[l][j]) * p_[r + 1 - l][j] % mods[j];
            ans[j] = (h_[r + 1][j] + mods[j] - cut) % mods[j];
        }
        return ans;
    }

    // 两个后缀的 LCP 用区间哈希二分，O(log n)，可跨使用相同编码的两个对象。
    int lcp(int i, const DoubleHash& other, int j) const {
        assert(0 <= i && i <= size() && 0 <= j && j <= other.size());
        int lo = 0, hi = std::min(size() - i, other.size() - j);
        while (lo < hi) {
            int m = lo + (hi - lo + 1) / 2;
            if (get(i, i + m - 1) == other.get(j, j + m - 1))
                lo = m;
            else
                hi = m - 1;
        }
        return lo;
    }

    int lcp(int i, int j) const { return lcp(i, *this, j); }
};

template <class S, class Encode = std::hash<typename S::value_type>>
DoubleHash rolling_hash(const S& s, Encode encode = {}) {
    return DoubleHash(s, encode);
}

class SuffixLCP {
    std::vector<int> rank_;
    std::vector<std::vector<int>> table_;

public:
    SuffixLCP(const std::vector<int>& rank, const std::vector<int>& height) : rank_(rank) {
        int n = rank.size();
        table_.push_back(height);
        for (int k = 1; (1LL << k) <= n; ++k) {
            int half = 1 << (k - 1), count = n - 2 * half + 1;
            std::vector<int> row(count);
            for (int i = 0; i < count; ++i)
                row[i] = std::min(table_.back()[i], table_.back()[i + half]);
            table_.push_back(std::move(row));
        }
    }

    int query(int i, int j) const {
        int n = rank_.size();
        assert(0 <= i && i <= n && 0 <= j && j <= n);
        if (i == j) return n - i;
        if (i == n || j == n) return 0;
        int l = rank_[i], r = rank_[j];
        if (l > r) std::swap(l, r);
        int k = 31 - __builtin_clz(unsigned(r - l));
        return std::min(table_[k][l + 1], table_[k][r - (1 << k) + 1]);
    }
};

struct SuffixData {
    std::vector<int> sa, rank, height;

    // 按需建 height 的 RMQ，O(n log n) 时间与空间，随后 query(i,j) 精确 O(1)。
    SuffixLCP lcp_index() const { return SuffixLCP(rank, height); }
};

// 倍增与计数排序 O(n log n)，额外空间 O(n)。height[r]=LCP(sa[r-1],sa[r])。
template <class S>
SuffixData suffix_array(const S& s) {
    int n = s.size();
    SuffixData out;
    auto& a = out.sa;
    auto& rk = out.rank;
    a.resize(n);
    rk.resize(n);
    out.height.resize(n);
    if (!n) return out;
    std::iota(a.begin(), a.end(), 0);
    std::sort(a.begin(), a.end(), [&](int i, int j) { return s[i] < s[j]; });
    int classes = 1;
    for (int i = 1; i < n; ++i) {
        classes += s[a[i - 1]] < s[a[i]];
        rk[a[i]] = classes - 1;
    }
    std::vector<int> order(n), next(n), end;
    for (int len = 1; classes < n;) {
        int k = 0;
        for (int u = n - len; u < n; ++u)
            order[k++] = u;
        for (int u : a)
            if (u >= len) order[k++] = u - len;
        end.assign(classes, 0);
        for (int u : order)
            ++end[rk[u]];
        std::partial_sum(end.begin(), end.end(), end.begin());
        for (int i = n - 1; i >= 0; --i) {
            int u = order[i];
            a[--end[rk[u]]] = u;
        }
        auto tail = [&](int i) {
            return i < n - len ? rk[i + len] : -1;
        };
        classes = 1;
        next[a[0]] = 0;
        for (int i = 1; i < n; ++i) {
            int x = a[i - 1], y = a[i];
            classes += (rk[x] != rk[y] || tail(x) != tail(y));
            next[y] = classes - 1;
        }
        next.swap(rk);
        len += std::min(len, n - len);
    }
    for (int i = 0, k = 0; i < n; ++i) {
        int r = rk[i];
        if (!r) {
            k = 0;
            continue;
        }
        int j = a[r - 1];
        while (i + k < n && j + k < n && s[i + k] == s[j + k])
            ++k;
        out.height[r] = k;
        if (k) --k;
    }
    return out;
}

template <class S>
int min_rotation(const S& s) {
    const int n = s.size();
    if (!n) return 0;
    int i = 0, j = 1, k = 0;
    while (i < n && j < n && k < n) {
        const auto& x = s[(std::size_t(i) + k) % n];
        const auto& y = s[(std::size_t(j) + k) % n];
        if (x == y) {
            ++k;
            continue;
        }
        if (y < x) {
            i += k + 1;
            if (i == j) ++i;
        } else {
            j += k + 1;
            if (i == j) ++j;
        }
        k = 0;
    }
    return std::min(i, j);
}

// Duval，返回字典序非增的 Lyndon 因子的闭区间，O(n)。
template <class S>
std::vector<std::pair<int, int>> lyndon(const S& s) {
    std::vector<std::pair<int, int>> out;
    int n = s.size();
    for (int i = 0; i < n;) {
        int j = i + 1, k = i;
        while (j < n && !(s[j] < s[k])) {
            k = s[k] == s[j] ? k + 1 : i;
            ++j;
        }
        int len = j - k;
        while (i <= k) {
            out.emplace_back(i, i + len - 1);
            i += len;
        }
    }
    return out;
}

// SAM 根为 0。节点含转移、后缀链接、最长长度以及出现次数。O(n log |Σ|)。
template <class T>
struct AutomatonNode {
    std::map<T, int> next;
    int link = -1, len = 0, occ = 0, first_end = -1;
};

template <class S>
auto build_sam(const S& s) {
    using Node = AutomatonNode<typename S::value_type>;
    std::vector<Node> a(1);
    a.reserve(2 * s.size() + 1);
    int last = 0;
    for (int i = 0; i < int(s.size()); ++i) {
        const auto& c = s[i];
        int u = a.size();
        a.emplace_back();
        a[u].len = a[last].len + 1;
        a[u].occ = 1;
        a[u].first_end = i;
        int p = last;
        while (p != -1 && a[p].next.emplace(c, u).second)
            p = a[p].link;
        if (p == -1)
            a[u].link = 0;
        else {
            int q = a[p].next.at(c);
            if (a[q].len == a[p].len + 1)
                a[u].link = q;
            else {
                int v = a.size();
                a.push_back(a[q]);
                a[v].len = a[p].len + 1;
                a[v].occ = 0;
                while (p != -1) {
                    auto it = a[p].next.find(c);
                    if (it == a[p].next.end() || it->second != q) break;
                    it->second = v;
                    p = a[p].link;
                }
                a[q].link = a[u].link = v;
            }
        }
        last = u;
    }
    std::vector<int> cnt(s.size() + 1), order(a.size());
    for (auto& v : a)
        ++cnt[v.len];
    std::partial_sum(cnt.begin(), cnt.end(), cnt.begin());
    for (int u = 0; u < int(a.size()); ++u)
        order[--cnt[a[u].len]] = u;
    for (int i = int(order.size()) - 1; i > 0; --i) {
        int u = order[i];
        a[a[u].link].occ += a[u].occ;
    }
    return a;
}

// PAM 的 0、1 分别为长度 -1、0 的虚根；真实节点从 2 开始。O(n log |Σ|)。
template <class S>
auto build_pam(const S& s) {
    using Node = AutomatonNode<typename S::value_type>;
    std::vector<Node> a(2);
    a.reserve(s.size() + 2);
    a[0].len = -1;
    a[0].link = a[1].link = 0;
    int last = 1;
    for (int i = 0; i < int(s.size()); ++i) {
        auto fit = [&](int u) {
            while (i - a[u].len - 1 < 0 || !(s[i - a[u].len - 1] == s[i]))
                u = a[u].link;
            return u;
        };
        int p = fit(last);
        auto it = a[p].next.find(s[i]);
        if (it != a[p].next.end())
            last = it->second;
        else {
            int u = a.size();
            a.emplace_back();
            a[u].len = a[p].len + 2;
            a[u].first_end = i;
            a[u].link = a[u].len == 1 ? 1 : a[fit(a[p].link)].next.at(s[i]);
            a[p].next[s[i]] = u;
            last = u;
        }
        ++a[last].occ;
    }
    for (int u = int(a.size()) - 1; u >= 2; --u)
        a[a[u].link].occ += a[u].occ;
    return a;
}

template <class T>
struct ACAutomaton {
    struct Node {
        std::map<T, int> next;
        int fail = 0;
    };

    std::vector<Node> a{1};
    std::vector<int> order{0}, terminal;

    int step(int u, const T& c) const {
        while (true) {
            auto it = a[u].next.find(c);
            if (it != a[u].next.end()) return it->second;
            if (!u) return 0;
            u = a[u].fail;
        }
    }

    // 按模式输入顺序给出现次数；可重叠，重复模式分别计数，空模式出现 n+1 次。
    template <class S>
    std::vector<int> count(const S& text) const {
        std::vector<int> freq(a.size()), out;
        out.reserve(terminal.size());
        int u = 0;
        freq[0] = 1;
        for (const auto& c : text) {
            u = step(u, c);
            ++freq[u];
        }
        for (int i = int(order.size()) - 1; i > 0; --i)
            freq[a[order[i]].fail] += freq[order[i]];
        for (int v : terminal)
            out.push_back(freq[v]);
        return out;
    }
};

template <class Patterns>
auto build_ac(const Patterns& patterns) {
    using T = typename Patterns::value_type::value_type;
    ACAutomaton<T> ac;
    for (const auto& pat : patterns) {
        int u = 0;
        for (const auto& c : pat) {
            auto [it, inserted] = ac.a[u].next.try_emplace(c, int(ac.a.size()));
            u = it->second;
            if (inserted) ac.a.emplace_back();
        }
        ac.terminal.push_back(u);
    }
    for (std::size_t i = 0; i < ac.order.size(); ++i) {
        int u = ac.order[i];
        for (const auto& e : ac.a[u].next) {
            int v = e.second;
            ac.a[v].fail = u ? ac.step(ac.a[u].fail, e.first) : 0;
            ac.order.push_back(v);
        }
    }
    return ac;
}
} // namespace cp::seq

namespace cp {
template <class T>
auto Sequence<T>::kmp_pi() const {
    return seq::kmp_pi(a);
}

template <class T>
auto Sequence<T>::kmp_find(const Sequence& pattern) const {
    return seq::kmp_find(a, pattern.a);
}

template <class T>
auto Sequence<T>::z_func() const {
    return seq::z_func(a);
}

template <class T>
auto Sequence<T>::manacher() const {
    return seq::manacher(a);
}

template <class T>
auto Sequence<T>::rolling_hash() const {
    return seq::rolling_hash(a);
}

template <class T>
template <class Encode>
auto Sequence<T>::rolling_hash(Encode encode) const {
    return seq::rolling_hash(a, std::move(encode));
}

template <class T>
auto Sequence<T>::suffix_array() const {
    return seq::suffix_array(a);
}

template <class T>
auto Sequence<T>::build_sam() const {
    return seq::build_sam(a);
}

template <class T>
auto Sequence<T>::build_pam() const {
    return seq::build_pam(a);
}

template <class T>
auto Sequence<T>::build_ac_automaton(const std::vector<std::vector<T>>& patterns) {
    return seq::build_ac(patterns);
}

template <class T>
auto Sequence<T>::min_rotation() const {
    return seq::min_rotation(a);
}

template <class T>
auto Sequence<T>::lyndon_factorization() const {
    return seq::lyndon(a);
}

template <class T>
int Sequence<T>::min_period() const {
    return seq::min_period(a);
}
} // namespace cp
