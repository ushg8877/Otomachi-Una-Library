////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/template.cpp
//
////////////////////////////////////////////////////////////////
#include <bits/stdc++.h>
using namespace std;
using ll = long long;
using ull = unsigned long long;
// DEBUG enables cerr/debug; LOCAL redirects Otomachi_Una.in/out.
#ifndef DEBUG
#define cerr                                                                                                 \
    for (; false;)                                                                                           \
    cerr
#endif
template <typename T>
inline constexpr T inf = T{};
template <>
inline constexpr int inf<int> = 1010000000;
template <>
inline constexpr long long inf<long long> = 2020000000000000000LL;
// 先声明两个重载，使 vector<array<...>> 和 array<vector<...>> 可以互相嵌套。
template <class T, size_t N>
istream& operator>>(istream&, array<T, N>&);
template <class T>
istream& operator>>(istream&, vector<T>&);
template <class T, size_t N>
ostream& operator<<(ostream&, const array<T, N>&);
template <class T>
ostream& operator<<(ostream&, const vector<T>&);

template <class T, size_t N>
istream& operator>>(istream& in, array<T, N>& a) {
    for (auto& x : a)
        if (!(in >> x)) break;
    return in;
}

template <class T>
istream& operator>>(istream& in, vector<T>& a) {
    if constexpr (is_same_v<T, bool>) {
        for (auto bit : a) {
            bool x;
            if (!(in >> x)) break;
            bit = x;
        }
    } else {
        for (auto& x : a)
            if (!(in >> x)) break;
    }
    return in;
}

// 调试输出保留最多 50 个元素，整行答案用 Sequence::print 或 Writer::print。
template <class Range>
ostream& print_preview(ostream& out, const Range& a) {
    out << '[';
    for (size_t i = 0; i < a.size(); ++i) {
        if (i) out << ',';
        if (i == 50) {
            out << "...(total " << a.size() << " elements)";
            break;
        }
        out << a[i];
    }
    return out << ']';
}

template <class T, size_t N>
ostream& operator<<(ostream& out, const array<T, N>& a) {
    return print_preview(out, a);
}

template <class T>
ostream& operator<<(ostream& out, const vector<T>& a) {
    return print_preview(out, a);
}

#ifdef DEBUG
#define DEBUG_1(x) #x "=" << (x)
#define DEBUG_2(x, y) DEBUG_1(x) << ", " << DEBUG_1(y)
#define DEBUG_3(x, y, z) DEBUG_2(x, y) << ", " << DEBUG_1(z)
#define DEBUG_4(x, y, z, w) DEBUG_3(x, y, z) << ", " << DEBUG_1(w)
#define DEBUG_5(x, y, z, w, a) DEBUG_4(x, y, z, w) << ", " << DEBUG_1(a)
#define DEBUG_6(x, y, z, w, a, b) DEBUG_5(x, y, z, w, a) << ", " << DEBUG_1(b)
#define DEBUG_7(x, y, z, w, a, b, c) DEBUG_6(x, y, z, w, a, b) << ", " << DEBUG_1(c)
#define DEBUG_8(x, y, z, w, a, b, c, d) DEBUG_7(x, y, z, w, a, b, c) << ", " << DEBUG_1(d)
#define DEBUG_9(x, y, z, w, a, b, c, d, e) DEBUG_8(x, y, z, w, a, b, c, d) << ", " << DEBUG_1(e)
#define DEBUG_10(x, y, z, w, a, b, c, d, e, f) DEBUG_9(x, y, z, w, a, b, c, d, e) << ", " << DEBUG_1(f)
#define GET_MACRO(_1, _2, _3, _4, _5, _6, _7, _8, _9, _10, NAME, ...) NAME
#define debug(...)                                                                                           \
    do {                                                                                                     \
        cerr << "(line " << __LINE__ << "): ";                                                               \
        cerr << GET_MACRO(__VA_ARGS__, DEBUG_10, DEBUG_9, DEBUG_8, DEBUG_7, DEBUG_6, DEBUG_5, DEBUG_4,       \
                          DEBUG_3, DEBUG_2, DEBUG_1)(__VA_ARGS__);                                           \
        cerr << endl;                                                                                        \
    } while (0)
#define debugl(s, ...)                                                                                       \
    do {                                                                                                     \
        cerr << "(line " << __LINE__ << "): <" << s << "> ";                                                 \
        cerr << GET_MACRO(__VA_ARGS__, DEBUG_10, DEBUG_9, DEBUG_8, DEBUG_7, DEBUG_6, DEBUG_5, DEBUG_4,       \
                          DEBUG_3, DEBUG_2, DEBUG_1)(__VA_ARGS__);                                           \
        cerr << endl;                                                                                        \
    } while (0)
#else
#define debug(...) ((void)0)
#define debugl(...) ((void)0)
#endif
// Generic monotone binary search on a closed integral interval. Empty result if no match.
// first_true(l,r,p) assumes false...true; last_true assumes true...false.
template <class Int, class Pred>
optional<Int> first_true(Int l, Int r, Pred&& pred) {
    static_assert(is_integral_v<Int> && sizeof(Int) <= 8);
    if (l > r || !pred(r)) return nullopt;
    while (l < r) {
        Int mid = l + ((__int128)r - l) / 2;
        if (pred(mid))
            r = mid;
        else
            l = mid + 1;
    }
    return l;
}

template <class Int, class Pred>
optional<Int> last_true(Int l, Int r, Pred&& pred) {
    static_assert(is_integral_v<Int> && sizeof(Int) <= 8);
    if (l > r || !pred(l)) return nullopt;
    while (l < r) {
        Int mid = r - ((__int128)r - l) / 2;
        if (pred(mid))
            l = mid;
        else
            r = mid - 1;
    }
    return l;
}

// first_bit / last_bit require nonzero arguments.
inline int last_bit(ull x) {
    assert(x);
    return 63 - __builtin_clzll(x);
}

inline int first_bit(ull x) {
    assert(x);
    return __builtin_ctzll(x);
}

inline int popc(ull x) {
    return __builtin_popcountll(x);
}

template <typename A, typename B>
inline bool chkmax(A& x, const B& y) {
    if (x < y) {
        x = y;
        return true;
    }
    return false;
}

template <typename A, typename B>
inline bool chkmin(A& x, const B& y) {
    if (x > y) {
        x = y;
        return true;
    }
    return false;
}

//////////////////////////////////////////////////////////////////
int main() {
#ifdef LOCAL
    if (!freopen("Otomachi_Una.in", "r", stdin)) return 1;
    if (!freopen("Otomachi_Una.out", "w", stdout)) return 1;
#endif
    ios::sync_with_stdio(false);
    cin.tie(0);
    cout.tie(0);
    return 0;
}

// end for basic/template.cpp
/////////////////////////
