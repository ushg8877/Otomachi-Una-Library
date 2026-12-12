#ifndef CP_BLANKS_BASIC_SEQUENCE_HPP
#define CP_BLANKS_BASIC_SEQUENCE_HPP

// GNU C++17。粘贴或包含在 basic/template.cpp 的 main 前，标准库头文件由底稿提供。
// cp::Sequence<int> a{3,1,2}; auto pref=a.prefix_sum(); a.sort(); a.print();
// cp::Sequence<int> zeros(3);         // 三个 0
// cp::Sequence<int> single{3};        // 一个 3
// auto seq=cp::Sequence<long long>::read(n);

namespace cp::seq {
// 32 位整数提升为 long long；64 位整数提升为 __int128。也可以显式指定累加类型。
template <class T>
using Accum =
    std::conditional_t<std::is_integral_v<T>, std::conditional_t<(sizeof(T) <= 4), long long, __int128>, T>;

template <class T>
struct Subarray {
    Accum<T> sum;
    int l, r;
};

// Compare 只要求严格弱序，判重和分配秩都使用该顺序定义的等价类。
template <class T, class Compare = std::less<>>
std::vector<T> unique_sorted(std::vector<T> a, Compare comp = {}) {
    if (!std::is_sorted(a.begin(), a.end(), comp)) std::sort(a.begin(), a.end(), comp);
    auto same = [&](const auto& x, const auto& y) {
        return !comp(x, y) && !comp(y, x);
    };
    a.erase(std::unique(a.begin(), a.end(), same), a.end());
    return a;
}

template <class T, class Compare = std::less<>>
std::vector<int> arg_sort(const std::vector<T>& a, Compare comp = {}) {
    std::vector<int> p(a.size());
    std::iota(p.begin(), p.end(), 0);
    auto before = [&](int i, int j) {
        return comp(a[i], a[j]);
    };
    if (!std::is_sorted(p.begin(), p.end(), before)) std::stable_sort(p.begin(), p.end(), before);
    return p;
}

// 对下标只排序一次，顺扫回填秩。字典保留每组的第一个原值。
template <class T, class Compare = std::less<>>
auto compress(const std::vector<T>& a, Compare comp = {}) {
    auto order = arg_sort(a, comp);
    std::vector<T> dict;
    std::vector<int> ranks(a.size());
    for (int i : order) {
        if (dict.empty() || comp(dict.back(), a[i])) dict.push_back(a[i]);
        ranks[i] = int(dict.size()) - 1;
    }
    return std::make_pair(std::move(ranks), std::move(dict));
}

template <class T>
auto run_length_encode(const std::vector<T>& a) {
    std::vector<std::pair<T, int>> runs;
    for (const auto& x : a) {
        if (!runs.empty() && runs.back().first == x)
            ++runs.back().second;
        else
            runs.emplace_back(x, 1);
    }
    return runs;
}

// 将值域 off..off+n-1 的排列转为内部 0..n-1；出现重复或越界值返回空 optional。
template <class T>
std::optional<std::vector<int>> normalize_perm(const std::vector<T>& a, int off) {
    static_assert(std::is_integral_v<T>, "permutation labels must be integral");
    if (!a.empty() && static_cast<__int128>(off) + a.size() - 1 > std::numeric_limits<int>::max())
        throw std::out_of_range("permutation labels must fit int");
    std::vector<int> p;
    p.reserve(a.size());
    std::vector<char> seen(a.size());
    for (auto v : a) {
        __int128 x = static_cast<__int128>(v) - off;
        if (x < 0 || x >= static_cast<__int128>(a.size()) || seen[static_cast<int>(x)]) return std::nullopt;
        int i = static_cast<int>(x);
        seen[i] = true;
        p.push_back(i);
    }
    return p;
}

// 归并下标而非元素，支持不可复制的对象。已有序时 O(n)，最坏 O(n log n)。
template <class T, class Compare = std::less<>>
long long inversions(const std::vector<T>& a, Compare comp = {}) {
    if (std::is_sorted(a.begin(), a.end(), comp)) return 0;
    std::vector<int> id(a.size()), left(a.size() / 2);
    std::iota(id.begin(), id.end(), 0);
    auto solve = [&](auto&& self, int l, int r) -> long long {
        if (r - l < 2) return 0;
        int m = l + (r - l) / 2;
        long long ans = self(self, l, m) + self(self, m, r);
        if (!comp(a[id[m]], a[id[m - 1]])) return ans;
        std::copy(id.begin() + l, id.begin() + m, left.begin());
        int i = 0, j = m, k = l;
        while (i < m - l && j < r) {
            if (comp(a[id[j]], a[left[i]])) {
                id[k++] = id[j++];
                ans += m - l - i;
            } else
                id[k++] = left[i++];
        }
        std::copy(left.begin() + i, left.begin() + (m - l), id.begin() + k);
        return ans;
    };
    return solve(solve, 0, int(a.size()));
}

template <class T>
int mex(const std::vector<T>& a) {
    static_assert(std::is_integral_v<T>, "mex needs integers");
    std::vector<char> seen(a.size() + 1);
    for (auto x : a)
        if (static_cast<__int128>(x) >= 0 && static_cast<__int128>(x) < static_cast<__int128>(seen.size()))
            seen[static_cast<std::size_t>(x)] = true;
    return static_cast<int>(std::find(seen.begin(), seen.end(), false) - seen.begin());
}

template <class T>
std::map<T, int> freq_map(const std::vector<T>& a) {
    std::map<T, int> f;
    for (const auto& x : a)
        ++f[x];
    return f;
}

template <class T>
std::optional<T> mode(const std::vector<T>& a) {
    std::optional<T> best;
    int count = 0;
    for (auto& [x, c] : freq_map(a))
        if (c > count) {
            best = x;
            count = c;
        }
    return best; // 并列取较小值
}

template <class T>
std::optional<T> majority_element(const std::vector<T>& a) {
    if (a.empty()) return std::nullopt;
    std::size_t candidate = 0;
    int balance = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!balance) candidate = i;
        balance += (a[candidate] == a[i] ? 1 : -1);
    }
    if (std::count(a.begin(), a.end(), a[candidate]) <= static_cast<std::ptrdiff_t>(a.size() / 2))
        return std::nullopt;
    return static_cast<T>(a[candidate]);
}

// 用同一个单调栈找四种最近邻。无解为 -1；strict=false 时等值也可作答案。
template <class T, class Better>
std::vector<int> nearest(const std::vector<T>& a, bool from_right, bool strict, Better better) {
    int n = static_cast<int>(a.size());
    std::vector<int> st, ans(n, -1);
    st.reserve(n);
    for (int k = 0; k < n; ++k) {
        int i = from_right ? n - 1 - k : k;
        while (!st.empty()) {
            auto j = st.back();
            if (strict ? better(a[j], a[i]) : !better(a[i], a[j])) break;
            st.pop_back();
        }
        if (!st.empty()) ans[i] = st.back();
        st.push_back(i);
    }
    return ans;
}

template <class T, class Better>
std::vector<T> sliding(const std::vector<T>& a, int k, Better better) {
    if (k <= 0) throw std::invalid_argument("window length must be positive");
    if (std::size_t(k) > a.size()) return {};
    std::vector<T> ans;
    ans.reserve(a.size() - k + 1);
    std::deque<int> q;
    for (int i = 0; i < static_cast<int>(a.size()); ++i) {
        if (!q.empty() && q.front() <= i - k) q.pop_front();
        while (!q.empty() && !better(a[q.back()], a[i]))
            q.pop_back();
        q.push_back(i);
        if (i >= k - 1) ans.push_back(a[q.front()]);
    }
    return ans;
}

template <class T>
std::optional<Subarray<T>> max_subarray_sum(const std::vector<T>& a) {
    if (a.empty()) return std::nullopt;
    using S = Accum<T>;
    S ending = a[0];
    int l = 0;
    Subarray<T> best{ending, 0, 0};
    for (int i = 1; i < static_cast<int>(a.size()); ++i) {
        if (ending < S{}) {
            ending = S(a[i]);
            l = i;
        } else
            ending = ending + S(a[i]);
        if (best.sum < ending) best = {ending, l, i};
    }
    return best;
}

template <class T>
Accum<T> largest_rectangle(const std::vector<T>& a) {
    using S = Accum<T>;
    S best{};
    std::vector<int> stack;
    int n = static_cast<int>(a.size());
    for (int i = 0; i <= n; ++i) {
        if (i < n && a[i] < T{}) throw std::invalid_argument("negative histogram height");
        while (!stack.empty() && (i == n || !(a[stack.back()] < a[i]))) {
            int p = stack.back();
            stack.pop_back();
            int left = stack.empty() ? 0 : stack.back() + 1;
            best = std::max(best, S(a[p]) * S(i - left));
        }
        if (i < n) stack.push_back(i);
    }
    return best;
}
} // namespace cp::seq

namespace cp {
template <class T>
struct Sequence {
private:
    static std::size_t checked_size(int n) {
        if (n < 0) throw std::invalid_argument("negative sequence size");
        return static_cast<std::size_t>(n);
    }

public:
    // 始终按 0..size()-1 存放；所有查询均读取当前内容。
    using value_type = T;
    using iterator = typename std::vector<T>::iterator;
    using const_iterator = typename std::vector<T>::const_iterator;
    std::vector<T> a;
    Sequence() = default;

    explicit Sequence(int n) : a(checked_size(n)) {}

    Sequence(int n, const T& value) : a(checked_size(n), value) {}

    explicit Sequence(std::vector<T> values) : a(std::move(values)) {}

    Sequence(std::initializer_list<T> values) : a(values) {}

    template <class U = T, std::enable_if_t<std::is_same_v<U, char>, int> = 0>
    explicit Sequence(std::string_view s) : a(s.begin(), s.end()) {}

    int size() const { return static_cast<int>(a.size()); }

    bool empty() const { return a.empty(); }

    auto begin() { return a.begin(); }

    auto end() { return a.end(); }

    auto begin() const { return a.begin(); }

    auto end() const { return a.end(); }

    decltype(auto) operator[](int i) { return a.at(i); }

    decltype(auto) operator[](int i) const { return a.at(i); }

    void resize(int n) { a.resize(checked_size(n)); }

    void resize(int n, const T& value) { a.resize(checked_size(n), value); }

    void reserve(int n) { a.reserve(checked_size(n)); }

    template <class... Args>
    decltype(auto) emplace_back(Args&&... args) {
        return a.emplace_back(std::forward<Args>(args)...);
    }

    decltype(auto) front() { return a.front(); }

    decltype(auto) front() const { return a.front(); }

    decltype(auto) back() { return a.back(); }

    decltype(auto) back() const { return a.back(); }

    void clear() { a.clear(); }

    void push_back(const T& value) { a.push_back(value); }

    void push_back(T&& value) { a.push_back(std::move(value)); }

    void pop_back() {
        assert(!a.empty());
        a.pop_back();
    }

    // 如 a.filter([](int x){return x>0;}).map([](int x){return 1LL*x*x;})。
    template <class F>
    auto map(F&& f) const {
        using U = std::decay_t<decltype(std::invoke(f, a[0]))>;
        Sequence<U> result;
        result.reserve(size());
        for (const auto& x : a)
            result.emplace_back(std::invoke(f, x));
        return result;
    }

    template <class Pred>
    Sequence filter(Pred&& keep) const {
        Sequence result;
        for (const auto& x : a)
            if (keep(x)) result.push_back(x);
        return result;
    }

    // 只取闭区间 [l,r]。l=r+1 表示空段。
    Sequence slice(int l, int r) const {
        if (l < 0 || r < l - 1 || r >= size()) throw std::out_of_range("invalid slice");
        return Sequence(std::vector<T>(a.begin() + l, a.begin() + (r + 1)));
    }

    template <class Info, class Op = std::plus<>>
    Info fold(Info init, Op op = {}) const {
        for (const auto& x : a)
            init = op(std::move(init), x);
        return init;
    }

    // sort 与 reverse 直接修改本对象；升序为默认顺序。
    template <class Compare = std::less<>>
    void sort(Compare comp = {}) {
        std::sort(a.begin(), a.end(), std::move(comp));
    }

    void reverse() { std::reverse(a.begin(), a.end()); }

    template <class S = seq::Accum<T>>
    S sum() const {
        S total{};
        for (const auto& value : a)
            total = total + S(value);
        return total;
    }

    std::optional<T> min() const {
        if (a.empty()) return std::nullopt;
        return static_cast<T>(*std::min_element(a.begin(), a.end()));
    }

    std::optional<T> max() const {
        if (a.empty()) return std::nullopt;
        return static_cast<T>(*std::max_element(a.begin(), a.end()));
    }

private:
    template <class Input>
    static std::vector<T> read_values(int n, int off, Input& in) {
        std::vector<T> v;
        v.reserve(checked_size(n) + off);
        if (off) v.emplace_back();
        for (int i = 0; i < n; ++i) {
            T x{};
            if (!(in >> x)) throw std::runtime_error("incomplete sequence");
            v.push_back(std::move(x));
        }
        return v;
    }

public:
    // auto a=Sequence<int>::read(n); read_1based 返回 b[1..n]，b[0] 空置。
    template <class Input = std::istream>
    static Sequence read(int n, Input& in = std::cin) {
        return Sequence(read_values(n, 0, in));
    }

    template <class Input = std::istream>
    static std::vector<T> read_1based(int n, Input& in = std::cin) {
        return read_values(n, 1, in);
    }

    template <class Output = std::ostream>
    void print(std::string_view sep = " ", Output& out = std::cout) const {
        for (int i = 0; i < size(); ++i) {
            if (i) out << sep;
            out << a[i];
        }
        out << '\n';
    }

    template <class S = seq::Accum<T>>
    std::vector<S> prefix_sum() const {
        std::vector<S> p(a.size() + 1);
        for (int i = 0; i < size(); ++i)
            p[i + 1] = p[i] + S(a[i]);
        return p;
    }

    template <class S = seq::Accum<T>>
    std::vector<S> suffix_sum() const {
        std::vector<S> s(a.size() + 1);
        for (int i = size(); i-- > 0;)
            s[i] = S(a[i]) + s[i + 1];
        return s;
    }

    template <class S = seq::Accum<T>>
    std::vector<S> diff() const {
        std::vector<S> d;
        d.reserve(a.size());
        for (int i = 0; i < size(); ++i)
            d.push_back(i ? S(a[i]) - S(a[i - 1]) : S(a[i]));
        return d;
    }

    template <class Compare = std::less<>>
    auto compress(Compare comp = {}) const {
        return seq::compress(a, comp);
    }

    template <class Compare = std::less<>>
    auto unique_sorted(Compare comp = {}) const {
        return seq::unique_sorted(a, comp);
    }

    template <class Compare = std::less<>>
    auto arg_sort(Compare comp = {}) const {
        return seq::arg_sort(a, comp);
    }

    auto run_length_encode() const { return seq::run_length_encode(a); }

    // 原地循环移位；负 k 表示反向，包含 LLONG_MIN。
    void rotate_left(long long k) {
        if (a.empty()) return;
        auto shift = k % size();
        if (shift < 0) shift += size();
        std::rotate(a.begin(), a.begin() + shift, a.end());
    }

    void rotate_right(long long k) {
        if (!a.empty()) rotate_left(-(k % size()));
    }

    bool is_sorted() const { return std::is_sorted(a.begin(), a.end()); }

    bool is_strictly_increasing() const {
        return std::adjacent_find(a.begin(), a.end(),
                                  [](const auto& x, const auto& y) { return !(x < y); }) == a.end();
    }

    bool is_palindrome() const { return std::equal(a.begin(), a.begin() + size() / 2, a.rbegin()); }

    bool is_permutation(int off = 1) const { return seq::normalize_perm(a, off).has_value(); }

    template <class Compare = std::less<>>
    auto inversions(Compare comp = {}) const {
        return seq::inversions(a, comp);
    }

    int mex() const { return seq::mex(a); }

    auto mode() const { return seq::mode(a); }

    auto majority_element() const { return seq::majority_element(a); }

    auto freq_map() const { return seq::freq_map(a); }

    int count_distinct() const { return static_cast<int>(freq_map().size()); }

    auto prev_smaller(bool strict = true) const { return seq::nearest(a, false, strict, std::less<>{}); }

    auto next_smaller(bool strict = true) const { return seq::nearest(a, true, strict, std::less<>{}); }

    auto prev_greater(bool strict = true) const { return seq::nearest(a, false, strict, std::greater<>{}); }

    auto next_greater(bool strict = true) const { return seq::nearest(a, true, strict, std::greater<>{}); }

    auto sliding_min(int k) const { return seq::sliding(a, k, std::less<>{}); }

    auto sliding_max(int k) const { return seq::sliding(a, k, std::greater<>{}); }

    auto max_subarray_sum() const { return seq::max_subarray_sum(a); }

    auto largest_rectangle() const { return seq::largest_rectangle(a); }

    // 按需包含 generic/seq-*.hpp，或用 generic/sequence.hpp 一次引入全部扩展。
    auto lis(bool strict = true) const;
    auto lds(bool strict = true) const;
    auto lcs(const Sequence& b) const;
    auto edit_distance(const Sequence& b) const;
    int edit_distance(const Sequence& b, int limit) const;
    auto cartesian_tree(bool is_min = true) const;
    auto build_cdq_pairs() const;

    template <class Op>
    auto build_st(Op op) const;
    auto build_fenwick() const;
    auto build_range_fenwick() const;
    template <class Op>
    auto build_segtree(Op op, T identity) const;
    template <class Tag>
    auto build_lazy_segtree() const;
    template <class Info, class Tag>
    auto build_lazy_segtree() const;
    auto build_persistent_segtree() const;
    auto build_wavelet_matrix() const;
    template <class Add, class Remove, class Report>
    void mo_query(const std::vector<std::pair<int, int>>& qs, Add add, Remove remove, Report report) const;
    template <class Add, class Remove, class Report>
    void mo_query(const std::vector<std::pair<int, T>>& updates, const std::vector<std::array<int, 3>>& qs,
                  Add add, Remove remove, Report report) const;

    auto inv_perm(int off = 0) const;
    auto compose(const Sequence& b, int off = 0) const;
    auto perm_cycles(int off = 0) const;
    auto perm_pow(long long k, int off = 0) const;
    auto perm_sign(int off = 0) const;
    auto cantor_rank(int off = 0) const;
    static auto cantor_unrank(int n, unsigned long long k, int off = 0);
    static auto cantor_unrank_largest(int n, unsigned long long k, int off = 0);
    int min_period() const;
    auto kmp_pi() const;
    auto kmp_find(const Sequence& pattern) const;
    auto z_func() const;
    auto manacher() const;
    auto rolling_hash() const;
    template <class Encode>
    auto rolling_hash(Encode encode) const;
    auto suffix_array() const;
    auto build_sam() const;
    auto build_pam() const;
    static auto build_ac_automaton(const std::vector<std::vector<T>>& patterns);
    auto min_rotation() const;
    auto lyndon_factorization() const;

    auto fft_mul(const Sequence& b) const;
    auto ntt_mul(const Sequence& b, int mod = 998244353) const;
    auto fwt_or(const Sequence& b) const;
    auto fwt_and(const Sequence& b) const;
    auto fwt_xor(const Sequence& b) const;
    auto poly_inv(int n, int mod = 998244353) const;
    auto poly_ln(int n, int mod = 998244353) const;
    auto poly_exp(int n, int mod = 998244353) const;
    auto poly_pow(unsigned long long k, int n, int mod = 998244353) const;
    auto poly_div_mod(const Sequence& b, int mod = 998244353) const;
    auto berlekamp_massey(int mod = 998244353) const;
    auto linear_recurrence_kth(unsigned long long k, int mod = 998244353) const;
    auto linear_recurrence_kth(const Sequence& coeff, unsigned long long k, int mod = 998244353) const;
    auto xor_basis() const;
    auto max_xor_pair() const;
    auto sos_dp() const;
    auto inverse_sos() const;
    auto subset_convolution(const Sequence& b) const;
};
} // namespace cp
#endif // CP_BLANKS_BASIC_SEQUENCE_HPP
