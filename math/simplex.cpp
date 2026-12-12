// 两阶段单纯形。最大化 c*x，约束为 A*x<=b 且 x>=0，所有参数按行存放。
// 最优时返回目标值与一组解。最坏迭代次数为指数级，每次换基 O(mn)。
// 例：BasicSimplex<double>::solve({{1}}, {2}, {1}) 的最优值为 2。
template <class Real>
struct BasicSimplex {
    static_assert(is_floating_point_v<Real>);

    enum Status { optimal, infeasible, unbounded };

    struct Result {
        Status status;
        Real value;
        vector<Real> x;
    };

    static Result solve(const vector<vector<Real>>& A, const vector<Real>& b, const vector<Real>& c,
                        Real eps = 1e-12L) {
        int m = (int)b.size(), n = (int)c.size(), aux = n + m;
        assert((int)A.size() == m && eps > 0);
        vector<int> basic(m), nonbasic(n + 1);
        vector<vector<Real>> d(m + 2, vector<Real>(n + 2));
        for (int i = 0; i < m; ++i) {
            assert((int)A[i].size() == n);
            copy(A[i].begin(), A[i].end(), d[i].begin());
            d[i][n] = -1;
            d[i][n + 1] = b[i];
            basic[i] = n + i;
        }
        iota(nonbasic.begin(), nonbasic.end(), 0);
        nonbasic[n] = aux;
        for (int j = 0; j < n; ++j)
            d[m][j] = -c[j];
        d[m + 1][n] = 1;
        auto pivot = [&](int r, int s) {
            Real inv = 1 / d[r][s];
            for (int i = 0; i < m + 2; ++i)
                if (i != r) {
                    // 只跳过精确的零，避免误删需参与消元的小量。
                    if (d[i][s] == 0) continue;
                    Real f = d[i][s] * inv;
                    for (int j = 0; j < n + 2; ++j)
                        if (j != s) d[i][j] -= d[r][j] * f;
                    d[i][s] = -f;
                }
            for (int j = 0; j < n + 2; ++j)
                if (j != s) d[r][j] *= inv;
            d[r][s] = inv;
            swap(basic[r], nonbasic[s]);
        };
        auto optimize = [&](int obj) {
            for (;;) {
                int s = -1;
                for (int j = 0; j <= n; ++j)
                    if (nonbasic[j] != aux && d[obj][j] < -eps && (s < 0 || nonbasic[j] < nonbasic[s])) s = j;
                if (s < 0) return true;
                int r = -1;
                Real best = 0;
                for (int i = 0; i < m; ++i)
                    if (d[i][s] > eps) {
                        Real ratio = d[i][n + 1] / d[i][s];
                        if (r < 0 || ratio < best - eps || (abs(ratio - best) <= eps && basic[i] < basic[r]))
                            r = i, best = ratio;
                    }
                if (r < 0) return false;
                pivot(r, s);
            }
        };
        int r = m ? (int)(min_element(b.begin(), b.end()) - b.begin()) : -1;
        if (r >= 0 && b[r] < -eps) {
            pivot(r, n);
            if (!optimize(m + 1) || d[m + 1][n + 1] < -eps) return {infeasible, 0, {}};
            for (int i = 0; i < m; ++i)
                if (basic[i] == aux) {
                    int s = -1;
                    for (int j = 0; j <= n; ++j)
                        if (abs(d[i][j]) > eps && (s < 0 || nonbasic[j] < nonbasic[s])) s = j;
                    if (s >= 0) pivot(i, s);
                }
        }
        if (!optimize(m)) return {unbounded, numeric_limits<Real>::infinity(), {}};
        vector<Real> x(n);
        for (int i = 0; i < m; ++i)
            if (basic[i] < n) x[basic[i]] = d[i][n + 1];
        return {optimal, d[m][n + 1], std::move(x)};
    }
};

using Simplex = BasicSimplex<long double>;
