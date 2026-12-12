//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/fwt.cpp
//
//////////////////////////////////////////////////////////////////
// Forward transform by default, inverse when true; positive power-of-2 size.
// Supports int, ll or mint; all integer intermediates must fit T.
template <typename T>
void fwt_and(vector<T>& a, bool inverse = false) {
    assert(!a.empty() && a.size() <= INT_MAX && !(a.size() & (a.size() - 1)));
    int n = a.size();
    for (int k = 1; k < n; k <<= 1)
        for (int i = 0; i < n; i += k << 1)
            for (int j = 0; j < k; j++) {
                if (inverse)
                    a[i + j] -= a[i + j + k];
                else
                    a[i + j] += a[i + j + k];
            }
}

// Forward transform by default, inverse when true; positive power-of-2 size.
// Supports int, ll or mint; all integer intermediates must fit T.
template <typename T>
void fwt_or(vector<T>& a, bool inverse = false) {
    assert(!a.empty() && a.size() <= INT_MAX && !(a.size() & (a.size() - 1)));
    int n = a.size();
    for (int k = 1; k < n; k <<= 1)
        for (int i = 0; i < n; i += k << 1)
            for (int j = 0; j < k; j++) {
                if (inverse)
                    a[i + j + k] -= a[i + j];
                else
                    a[i + j + k] += a[i + j];
            }
}

// Forward transform by default, inverse when true; positive power-of-2 size.
// Supports int, ll or mint; all integer intermediates must fit T.
template <typename T>
void fwt_xor(vector<T>& a, bool inverse = false) {
    assert(!a.empty() && a.size() <= INT_MAX && !(a.size() & (a.size() - 1)));
    int n = a.size();
    T inv2 = 1;
    if constexpr (is_floating_point_v<T>)
        if (inverse) inv2 = T(1) / T(2);
    for (int k = 1; k < n; k <<= 1)
        for (int i = 0; i < n; i += k << 1)
            for (int j = 0; j < k; j++) {
                if constexpr (is_integral_v<T>) {
                    using W = conditional_t<(sizeof(T) <= 4), long long, __int128>;
                    W x = a[i + j], y = a[i + j + k], u = x + y, v = x - y;
                    if (inverse) {
                        assert(u % 2 == 0 && v % 2 == 0);
                        u /= 2;
                        v /= 2;
                    }
                    assert(numeric_limits<T>::lowest() <= u && u <= numeric_limits<T>::max());
                    assert(numeric_limits<T>::lowest() <= v && v <= numeric_limits<T>::max());
                    a[i + j] = T(u);
                    a[i + j + k] = T(v);
                } else {
                    T x = a[i + j], y = a[i + j + k];
                    a[i + j] = x + y;
                    a[i + j + k] = x - y;
                    if constexpr (is_floating_point_v<T>)
                        if (inverse) {
                            a[i + j] *= inv2;
                            a[i + j + k] *= inv2;
                        }
                }
            }
    if constexpr (!is_integral_v<T> && !is_floating_point_v<T>) {
        if (inverse) {
            T scale = T(1) / T(n);
            for (T& x : a)
                x *= scale;
        }
    }
}

// 允许传自定义可逆变换：transform(a,false) 进行正变换，true 为逆变换。
// 输入长度补至最小的二次幂。例：conv_xor(vector<int>{1,2},{3,4}) 得到 {11,10}。
template <class T, class Transform>
vector<T> bit_convolution(vector<T> a, vector<T> b, Transform transform) {
    if (a.empty() || b.empty()) return {};
    assert(max(a.size(), b.size()) <= (1u << 30));
    int n = 1;
    while (n < (int)max(a.size(), b.size()))
        n <<= 1;
    a.resize(n);
    b.resize(n);
    transform(a, false);
    transform(b, false);
    for (int i = 0; i < n; ++i)
        a[i] *= b[i];
    transform(a, true);
    return a;
}

template <class T>
vector<T> conv_and(vector<T> a, vector<T> b) {
    return bit_convolution(move(a), move(b), fwt_and<T>);
}

template <class T>
vector<T> conv_or(vector<T> a, vector<T> b) {
    return bit_convolution(move(a), move(b), fwt_or<T>);
}

template <class T>
vector<T> conv_xor(vector<T> a, vector<T> b) {
    return bit_convolution(move(a), move(b), fwt_xor<T>);
}

// end for polynomial/fwt.cpp
/////////////////////////
// !!!!! Integer intermediates must fit T; mint XOR needs an inverse of 2. !!!!
