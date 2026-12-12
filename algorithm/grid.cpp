// 0-based 网格。Grid<char> g; g.read(h,w); auto d=g.grid_bfs({r,c});
// Grid<long long> a; a.read(h,w); auto ps=a.prefix_sum_2d(); ps.query_rect(r1,c1,r2,c2);
// 所有矩形为半开区间 [r1,r2) × [c1,c2)。前缀、差分均是调用当时网格的独立快照。
template <class T>
struct Grid {
    using Cell = pair<int, int>;
    int h = 0, w = 0;
    vector<vector<T>> a;
    Grid() = default;

    Grid(int rows, int cols, T value = T{}) : h(rows), w(cols), a(h, vector<T>(w, value)) {}

    void read(int rows, int cols, istream& input = cin) {
        *this = Grid(rows, cols);
        for (auto& row : a)
            for (int c = 0; c < w; ++c) {
                T value;
                input >> value;
                row[c] = value;
            }
    }

    bool in(int r, int c) const { return 0 <= r && r < h && 0 <= c && c < w; }

    template <class Visit>
    void each_neighbor(int r, int c, int dirs, Visit&& visit) const {
        assert(dirs == 4 || dirs == 8);
        const int dr[] = {-1, 0, 1, 0, -1, -1, 1, 1}, dc[] = {0, 1, 0, -1, -1, 1, -1, 1};
        for (int i = 0; i < dirs; ++i)
            if (in(r + dr[i], c + dc[i])) visit(r + dr[i], c + dc[i]);
    }

    vector<Cell> adj4(int r, int c) const {
        vector<Cell> res;
        res.reserve(4);
        each_neighbor(r, c, 4, [&](int i, int j) { res.emplace_back(i, j); });
        return res;
    }

    vector<Cell> adj8(int r, int c) const {
        vector<Cell> res;
        res.reserve(8);
        each_neighbor(r, c, 8, [&](int i, int j) { res.emplace_back(i, j); });
        return res;
    }

    void rotate90() {
        Grid rotated(w, h);
        for (int r = 0; r < h; ++r)
            for (int c = 0; c < w; ++c)
                rotated.a[c][h - 1 - r] = move(a[r][c]);
        *this = move(rotated);
    }

    void flip_h() {
        for (auto& row : a)
            reverse(row.begin(), row.end());
    } // 左右镜像

    void flip_v() { reverse(a.begin(), a.end()); } // 上下镜像

    template <class S>
    struct Prefix {
        vector<vector<S>> p;

        S query_rect(int r1, int c1, int r2, int c2) const {
            assert(0 <= r1 && r1 <= r2 && r2 < (int)p.size() && 0 <= c1 && c1 <= c2 && c2 < (int)p[0].size());
            return p[r2][c2] - p[r1][c2] - p[r2][c1] + p[r1][c1];
        }
    };

    // 默认整型网格以 long long 累加。需要更宽时用 g.prefix_sum_2d<__int128>()。
    template <class S = conditional_t<is_integral_v<T>, long long, T>>
    Prefix<S> prefix_sum_2d() const {
        Prefix<S> res{vector<vector<S>>(h + 1, vector<S>(w + 1))};
        for (int r = 0; r < h; ++r) {
            S row{};
            for (int c = 0; c < w; ++c) {
                row += S(a[r][c]);
                res.p[r + 1][c + 1] = row + res.p[r][c + 1];
            }
        }
        return res;
    }

    template <class S>
    struct Diff {
        int h, w;
        vector<vector<S>> d;

        void add_rect(int r1, int c1, int r2, int c2, S x) {
            assert(0 <= r1 && r1 <= r2 && r2 <= h && 0 <= c1 && c1 <= c2 && c2 <= w);
            if (r1 == r2 || c1 == c2) return;
            d[r1][c1] += x;
            d[r2][c1] -= x;
            d[r1][c2] -= x;
            d[r2][c2] += x;
        }

        // 恢复当前网格，可重复调用，随后还能继续加矩形。
        vector<vector<S>> values() const {
            vector<vector<S>> out(h, vector<S>(w));
            for (int r = 0; r < h; ++r) {
                S row{};
                for (int c = 0; c < w; ++c) {
                    row += d[r][c];
                    out[r][c] = r ? row + out[r - 1][c] : row;
                }
            }
            return out;
        }
    };

    template <class S = conditional_t<is_integral_v<T>, long long, T>>
    Diff<S> diff_2d() const {
        Diff<S> res{h, w, vector<vector<S>>(h + 1, vector<S>(w + 1))};
        for (int r = 0; r < h; ++r)
            for (int c = 0; c < w; ++c)
                res.add_rect(r, c, r + 1, c + 1, S(a[r][c]));
        return res;
    }

    // 四邻 BFS，距离按步数计，墙与不可达位置均为 -1。多源中被墙占据的起点跳过。
    vector<vector<int>> multi_bfs(const vector<Cell>& sources, T wall = T('#')) const {
        return bfs_if(sources, [&](int r, int c) { return a[r][c] != wall; });
    }

    // 可传任意可通行谓词，dirs=8 时允许对角步。每个格子至多入队一次。
    template <class Passable>
    vector<vector<int>> bfs_if(const vector<Cell>& sources, Passable&& passable, int dirs = 4) const {
        vector<vector<int>> d(h, vector<int>(w, -1));
        queue<Cell> q;
        for (auto [r, c] : sources) {
            assert(in(r, c));
            if (d[r][c] < 0 && passable(r, c)) {
                d[r][c] = 0;
                q.emplace(r, c);
            }
        }
        while (!q.empty()) {
            auto [r, c] = q.front();
            q.pop();
            each_neighbor(r, c, dirs, [&](int i, int j) {
                if (d[i][j] < 0 && passable(i, j)) {
                    d[i][j] = d[r][c] + 1;
                    q.emplace(i, j);
                }
            });
        }
        return d;
    }

    // 值为 0/1 的边权由 cost(from,to) 给出，负数表示禁行。不可达为 -1。
    template <class Cost>
    vector<vector<int>> bfs01(Cell start, Cost&& cost, int dirs = 4) const {
        assert(in(start.first, start.second));
        vector<vector<int>> d(h, vector<int>(w, -1));
        deque<pair<int, Cell>> q;
        d[start.first][start.second] = 0;
        q.emplace_back(0, start);
        while (!q.empty()) {
            auto [distance, u] = q.front();
            q.pop_front();
            if (distance != d[u.first][u.second]) continue;
            each_neighbor(u.first, u.second, dirs, [&](int i, int j) {
                Cell v{i, j};
                int w = cost(u, v);
                if (w < 0) return;
                assert(w <= 1);
                int nd = distance + w;
                if (d[i][j] >= 0 && nd >= d[i][j]) return;
                d[i][j] = nd;
                if (w)
                    q.emplace_back(nd, v);
                else
                    q.emplace_front(nd, v);
            });
        }
        return d;
    }

    vector<vector<int>> grid_bfs(Cell start, T wall = T('#')) const { return multi_bfs({start}, wall); }
};
