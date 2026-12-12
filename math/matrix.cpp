// 乘法、幂、任意模行列式可独立使用。逆与秩需先粘贴 math/gaussian-elimination.cpp。
// Matrix<T> 的每一行等长。T 可取整数、浮点或 ModInt，整数运算须能用 T 表示。
// 自定义半环 S 提供 S{}、S::one()、operator+、operator*。普通数值沿用 T(0)、T(1)、operator+=。
// 例：Matrix<cp::MinPlus<int>> a(2, vector<cp::MinPlus<int>>(2)); // 先 include generic/semiring.hpp
// a[0][1]=cp::MinPlus<int>(4); a[1][0]=cp::MinPlus<int>(5); auto two=mat_pow(a,2); // two[0][0].value==9
namespace matrix_detail {
template <class T, class = void>
struct uses_semiring : false_type {};

template <class T>
struct uses_semiring<T, void_t<decltype(T::one())>> : true_type {};

template <class T>
T zero() {
    if constexpr (uses_semiring<T>::value)
        return T{};
    else
        return T(0);
}

template <class T>
T one() {
    if constexpr (uses_semiring<T>::value)
        return T::one();
    else
        return T(1);
}
} // namespace matrix_detail
template <class T>
using Matrix = vector<vector<T>>;

template <class T>
Matrix<T> mat_mul(const Matrix<T>& a, const Matrix<T>& b) {
    int k = (int)b.size(), m = k ? (int)b[0].size() : 0;
    for (const auto& row : b)
        assert((int)row.size() == m);
    Matrix<T> c(a.size(), vector<T>(m, matrix_detail::zero<T>()));
    for (size_t i = 0; i < a.size(); ++i) {
        assert((int)a[i].size() == k);
        for (int j = 0; j < k; ++j) {
            const auto& weight = a[i][j];
            // 普通整数允许跳过零项。半环不要求可比较，浮点仍保留 IEEE 乘法语义。
            if constexpr (is_integral_v<T>)
                if (!weight) continue;
            for (int t = 0; t < m; ++t) {
                if constexpr (matrix_detail::uses_semiring<T>::value || is_same_v<T, bool>)
                    c[i][t] = c[i][t] + weight * b[j][t];
                else
                    c[i][t] += weight * b[j][t];
            }
        }
    }
    return c;
}

template <class T>
Matrix<T> mat_pow(Matrix<T> a, unsigned long long e) {
    int n = (int)a.size();
    Matrix<T> res(n, vector<T>(n, matrix_detail::zero<T>()));
    for (int i = 0; i < n; ++i) {
        assert((int)a[i].size() == n);
        res[i][i] = matrix_detail::one<T>();
    }
    while (e) {
        if (e & 1) res = mat_mul(res, a);
        e >>= 1;
        if (e) a = mat_mul(a, a);
    }
    return res;
}

// 右乘列向量。例：mat_apply_pow(Matrix<int>{{1,1},{1,0}},5,{1,0}) 得到 {8,5}。
template <class T>
vector<T> mat_apply(const Matrix<T>& a, const vector<T>& v) {
    vector<T> result(a.size(), matrix_detail::zero<T>());
    for (size_t i = 0; i < a.size(); ++i) {
        assert(a[i].size() == v.size());
        for (size_t j = 0; j < v.size(); ++j) {
            if constexpr (matrix_detail::uses_semiring<T>::value || is_same_v<T, bool>)
                result[i] = result[i] + a[i][j] * v[j];
            else
                result[i] += a[i][j] * v[j];
        }
    }
    return result;
}

// 求 A^e v。每个置位只用 O(n²) 乘向量，平方仍为 O(n³)。
template <class T>
vector<T> mat_apply_pow(Matrix<T> a, ull e, vector<T> v) {
    assert(a.size() == v.size());
    for (const auto& row : a)
        assert(row.size() == a.size());
    while (e) {
        if (e & 1) v = mat_apply(a, v);
        e >>= 1;
        if (e) a = mat_mul(a, a);
    }
    return v;
}

// 欧几里得消元，O(n^3 log mod)。mod 可为任意正整数。
long long det_mod(Matrix<long long> a, long long mod) {
    assert(mod > 0);
    int n = (int)a.size();
    auto norm = [mod](__int128 x) {
        x %= mod;
        return (long long)(x < 0 ? x + mod : x);
    };
    for (auto& row : a) {
        assert((int)row.size() == n);
        for (auto& v : row)
            v = norm(v);
    }
    long long ans = 1 % mod;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j)
            while (a[j][i]) {
                long long q = a[i][i] / a[j][i];
                for (int k = i; k < n; ++k)
                    a[i][k] = norm(a[i][k] - (__int128)q * a[j][k]);
                swap(a[i], a[j]);
                ans = norm(-ans);
            }
        if (!a[i][i]) return 0;
        ans = norm((__int128)ans * a[i][i]);
    }
    return ans;
}
// Gauss<T> 使用与求解方程组相同的选主元与零判据。T 为浮点数或域类型。
template <class T>
struct Gauss;

template <class T>
int mat_rank(Matrix<T> a, long double eps = 1e-12L) {
    int m = a.empty() ? 0 : (int)a[0].size();
    for (auto& row : a) {
        assert((int)row.size() == m);
        row.push_back(T(0));
    }
    Gauss<T> g;
    g.eps = eps;
    g.solve(std::move(a), m);
    return g.rank;
}

// Gauss-Jordan，O(n^3)。奇异矩阵返回 nullopt。
template <class T>
optional<Matrix<T>> mat_inverse(Matrix<T> a, long double eps = 1e-12L) {
    int n = (int)a.size();
    Gauss<T> g;
    g.eps = eps;
    for (int i = 0; i < n; ++i) {
        assert((int)a[i].size() == n);
        a[i].resize(2 * n, T(0));
        a[i][i + n] = T(1);
    }
    for (int i = 0; i < n; ++i) {
        int p = g.pivot(a, i, i);
        if (p < 0) return nullopt;
        swap(a[p], a[i]);
        T inv = T(1) / a[i][i];
        for (int j = i; j < 2 * n; ++j)
            a[i][j] *= inv;
        for (int k = 0; k < n; ++k)
            if (k != i) {
                T f = a[k][i];
                if (g.zero(f)) continue;
                a[k][i] = T(0);
                for (int j = i + 1; j < 2 * n; ++j)
                    a[k][j] -= f * a[i][j];
            }
    }
    for (auto& row : a)
        row.erase(row.begin(), row.begin() + n);
    return a;
}
