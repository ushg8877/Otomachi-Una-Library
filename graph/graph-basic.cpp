// graph/graph-basic.cpp | GNU C++17，粘到 basic/template.cpp 的 main 前。
// Graph<> g(n) 为无向图，Graph<true> g(n) 为有向图。点与边均从 0 编号。
// g.read_wedge(m) 默认读入 1-based 端点，g.add_edge(u,v,w) 直接用 0-based。
// 边表 edges 每条输入边只存一次，adj 的两个无向弧共享 id。请通过建图接口修改图。
// 常用调用
//   auto d = g.bfs(0);                      // 按边数计距，不可达为 -1
//   auto d = g.dijkstra(0);                 // 非负边权，不可达为 g.INF
//   auto [cost, ids, cc] = g.mst_kruskal(); // 无向图；cc==1 时为生成树
//   auto id = g.scc();                      // 分量编号沿拓扑序递增
// 查找更多接口
//   建图      read_edge / read_wedge / read_fa / read_matrix / read_grid
//   最短路    zero_one_bfs / bellman_ford / johnson / shortest_path_dag / k_shortest_paths
//   生成树    second_mst / kruskal_rebuild_tree / directed_mst / steiner_tree / count_spanning_trees
//   遍历      topo_sort / euler_path / hamilton_path
//   连通性    find_cycle / two_sat / bridges / vbcc / build_block_cut_tree / build_dominator_tree
//   特殊图    chordal_peo / decompose_functional_graph / count_4_cycles / transitive_closure
//   网络流    max_flow / min_cut / min_cost_slope / bounded_mcmf / gomory_hu_tree / global_min_cut
//   匹配与团  bipartite_matching / km_matching / general_weighted_matching / max_clique
template <bool Directed = false>
struct Graph {
    using Weight = long long;
    static constexpr Weight INF = LLONG_MAX, NEG_INF = LLONG_MIN;

    struct Edge {
        int u, v;
        Weight w;
    };

    struct Arc {
        int to, id;
        Weight w;
    };

    int n;
    vector<Edge> edges;
    vector<vector<Arc>> adj;
    vector<int> indegree;

    explicit Graph(int size = 0) { resize(size); }

    void resize(int size) {
        assert(size >= 0);
        n = size;
        edges.clear();
        adj.assign(n, {});
        indegree.assign(n, 0);
    }

    void clear() { resize(0); }

    // 预留总边数，不改变已有边编号。
    void reserve_edges(int m) {
        assert(m >= 0);
        edges.reserve(m);
    }

    int add_edge(int u, int v, Weight w = 1) {
        assert(0 <= u && u < n && 0 <= v && v < n && edges.size() < INT_MAX);
        int id = edges.size();
        edges.push_back({u, v, w});
        adj[u].push_back({v, id, w});
        ++indegree[v];
        if constexpr (!Directed) {
            adj[v].push_back({u, id, w});
            ++indegree[u];
        }
        return id;
    }

    int out_deg(int u) const { return (int)adj[u].size(); }

    int in_deg(int u) const { return indegree[u]; }

    int deg(int u) const { return Directed ? in_deg(u) + out_deg(u) : out_deg(u); }

    // 从流中追加边。父亲数组读 n-1 项，依次给内部点 1..n-1 加 父 -> 子。
    void read_edge(int m, int off = 1, istream& in = cin) {
        if (m > 0 && edges.empty()) reserve_edges(m);
        for (int i = 0, u, v; i < m; ++i) {
            in >> u >> v;
            add_edge(u - off, v - off);
        }
    }

    void read_wedge(int m, int off = 1, istream& in = cin) {
        if (m > 0 && edges.empty()) reserve_edges(m);
        for (int i = 0, u, v; i < m; ++i) {
            Weight w;
            in >> u >> v >> w;
            add_edge(u - off, v - off, w);
        }
    }

    void read_fa(int off = 1, istream& in = cin) {
        for (int v = 1, p; v < n; ++v) {
            in >> p;
            add_edge(p - off, v);
        }
    }

    void read_wfa(int off = 1, istream& in = cin) {
        for (int v = 1, p; v < n; ++v) {
            Weight w;
            in >> p >> w;
            add_edge(p - off, v, w);
        }
    }

    // 无向矩阵应对称，只取上三角（含对角线），no_edge 表示无边。
    void read_matrix(Weight no_edge = 0, istream& in = cin) {
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < n; ++v) {
                Weight w;
                in >> w;
                if (w != no_edge && (Directed || u <= v)) add_edge(u, v, w);
            }
    }

    // 重建为 h*w 个点。读 h 行字符，(r,c) 的编号为 r*w+c，墙保留为孤点。
    void read_grid(int h, int w, int dirs = 4, char wall = '#', istream& in = cin) {
        assert(h >= 0 && w > 0 && 1LL * h * w <= INT_MAX && (dirs == 4 || dirs == 8));
        vector<string> grid(h);
        for (auto& row : grid) {
            in >> row;
            assert((int)row.size() == w);
        }
        resize(h * w);
        const int dr[] = {-1, 0, 1, 0, -1, -1, 1, 1}, dc[] = {0, 1, 0, -1, -1, 1, -1, 1};
        for (int r = 0; r < h; ++r)
            for (int c = 0; c < w; ++c)
                if (grid[r][c] != wall) {
                    for (int k = 0; k < dirs; ++k) {
                        int a = r + dr[k], b = c + dc[k], u = r * w + c;
                        if (a < 0 || a >= h || b < 0 || b >= w || grid[a][b] == wall) continue;
                        if (Directed || u < a * w + b) add_edge(u, a * w + b);
                    }
                }
    }

    Graph reverse() const {
        Graph g(n);
        g.reserve_edges(edges.size());
        for (int u = 0; u < n; ++u)
            g.adj[u].reserve(in_deg(u));
        for (auto e : edges)
            g.add_edge(e.v, e.u, e.w);
        return g;
    }

    Graph<false> to_undirected() const {
        Graph<false> g(n);
        g.reserve_edges(edges.size());
        for (int u = 0; u < n; ++u)
            g.adj[u].reserve(deg(u));
        for (auto e : edges)
            g.add_edge(e.u, e.v, e.w);
        return g;
    }

    // 按简单图取补，无自环，边权为 1。O(n^2+m)。
    Graph complement() const {
        Graph g(n);
        vector<int> seen(n, -1);
        for (int u = 0; u < n; ++u) {
            for (auto a : adj[u])
                seen[a.to] = u;
            for (int v = Directed ? 0 : u + 1; v < n; ++v)
                if (u != v && seen[v] != u) g.add_edge(u, v);
        }
        return g;
    }

    // ---------------- 最短路与差分约束 ----------------
    // 最短路。无权距离不可达为 -1；带权距离用 INF / NEG_INF 表示不可达 / 负无穷。
    // 所有要返回的有限距离、生成树权重均须严格位于 (LLONG_MIN, LLONG_MAX)。
    static Weight finite(__int128 x) {
        if (x <= NEG_INF || x >= INF) throw overflow_error("Graph weight out of range");
        return (Weight)x;
    }

    vector<int> multi_bfs(const vector<int>& sources) const {
        vector<int> d(n, -1), q;
        q.reserve(n);
        for (int s : sources)
            if (d.at(s) == -1) {
                d[s] = 0;
                q.push_back(s);
            }
        for (size_t i = 0; i < q.size(); ++i)
            for (auto a : adj[q[i]])
                if (d[a.to] == -1) {
                    d[a.to] = d[q[i]] + 1;
                    q.push_back(a.to);
                }
        return d;
    }

    vector<int> bfs(int s) const { return multi_bfs({s}); }

    vector<Weight> zero_one_bfs(int s) const {
        vector<Weight> d(n, INF);
        deque<pair<Weight, int>> q;
        d.at(s) = 0;
        q.emplace_back(0, s);
        while (!q.empty()) {
            auto [du, u] = q.front();
            q.pop_front();
            if (du != d[u]) continue;
            for (auto [v, id, w] : adj[u]) {
                assert(w == 0 || w == 1);
                if (du + w >= d[v]) continue;
                d[v] = du + w;
                if (w)
                    q.emplace_back(d[v], v);
                else
                    q.emplace_front(d[v], v);
            }
        }
        return d;
    }

    struct Paths {
        vector<Weight> dist;
        vector<int> parent;
        bool negative_cycle;

        // 单次搜索后可多次还原路径，O(路径长度)。
        vector<int> path_to(int t) const {
            if (dist.at(t) == INF || dist[t] == NEG_INF) return {};
            vector<int> path;
            for (int u = t; u != -1; u = parent[u])
                path.push_back(u);
            std::reverse(path.begin(), path.end());
            return path;
        }
    };

    // 非负权，O((n+m) log(m+2))。skip 可屏蔽一条原边。
    // auto result=g.dijkstra_paths(s); auto vertices=result.path_to(t);
    Paths dijkstra_paths(int s, int skip = -1) const {
        vector<Weight> dist(n, INF);
        vector<int> parent(n, -1);
        using Item = pair<Weight, int>;
        priority_queue<Item, vector<Item>, greater<Item>> heap;
        dist.at(s) = 0;
        heap.emplace(0, s);
        while (!heap.empty()) {
            auto [du, u] = heap.top();
            heap.pop();
            if (du != dist[u]) continue;
            for (auto [v, id, w] : adj[u])
                if (id != skip) {
                    assert(w >= 0);
                    __int128 candidate = (__int128)du + w;
                    if (candidate < dist[v]) {
                        dist[v] = finite(candidate);
                        parent[v] = u;
                        heap.emplace(dist[v], v);
                    }
                }
        }
        return {move(dist), move(parent), false};
    }

    vector<Weight> dijkstra(int s) const { return dijkstra_paths(s).dist; }

    static constexpr __int128 BIG = (__int128)1 << 120;

    Paths pack_paths(const vector<__int128>& dist, vector<int> parent, const vector<char>& unbounded) const {
        vector<Weight> result(n);
        bool has_negative_cycle = false;
        for (int i = 0; i < n; ++i) {
            if (unbounded[i]) {
                has_negative_cycle = true;
                result[i] = NEG_INF;
                parent[i] = -1;
            } else
                result[i] = dist[i] == BIG ? INF : finite(dist[i]);
        }
        return {move(result), move(parent), has_negative_cycle};
    }

    // O(nm)。第 n 轮仍可松弛的点与它们能到达的点，距离均为负无穷。
    Paths bellman_ford(int s) const {
        vector<__int128> dist(n, BIG);
        vector<int> parent(n, -1), seeds;
        dist.at(s) = 0;
        for (int i = 0; i < n; ++i) {
            bool changed = false;
            for (int u = 0; u < n; ++u)
                if (dist[u] != BIG)
                    for (auto a : adj[u])
                        if (dist[a.to] > dist[u] + a.w) {
                            dist[a.to] = dist[u] + a.w;
                            parent[a.to] = u;
                            changed = true;
                            if (i == n - 1) seeds.push_back(a.to);
                        }
            if (!changed) break;
        }
        vector<char> unbounded(n);
        if (!seeds.empty()) {
            auto reach = multi_bfs(seeds);
            for (int i = 0; i < n; ++i)
                unbounded[i] = reach[i] >= 0;
        }
        return pack_paths(dist, move(parent), unbounded);
    }

    // 见证路径长达 n 条边时，改用 Bellman-Ford 标出所有受负环影响的点。
    Paths spfa(int s) const {
        vector<__int128> dist(n, BIG);
        vector<int> parent(n, -1), edge_count(n);
        queue<int> pending;
        vector<char> queued(n);
        dist.at(s) = 0;
        pending.push(s);
        queued[s] = true;
        while (!pending.empty()) {
            int u = pending.front();
            pending.pop();
            queued[u] = false;
            for (auto a : adj[u])
                if (dist[u] + a.w < dist[a.to]) {
                    int v = a.to;
                    dist[v] = dist[u] + a.w;
                    parent[v] = u;
                    edge_count[v] = edge_count[u] + 1;
                    if (edge_count[v] >= n) return bellman_ford(s);
                    if (!queued[v]) {
                        queued[v] = true;
                        pending.push(v);
                    }
                }
        }
        return pack_paths(dist, move(parent), vector<char>(n));
    }

    Paths weighted_paths(int s) const {
        for (auto e : edges)
            if (e.w < 0) return bellman_ford(s);
        return dijkstra_paths(s);
    }

    // 返回 s..t 的点序列，不可达或距离为负无穷时为空。
    vector<int> get_path(int s, int t) const { return weighted_paths(s).path_to(t); }

    // 全源最短路 O(n^3)。负环影响到的点对标为 NEG_INF。
    vector<vector<Weight>> floyd() const {
        vector<vector<__int128>> d(n, vector<__int128>(n, BIG));
        for (int u = 0; u < n; ++u) {
            d[u][u] = 0;
            for (auto a : adj[u])
                d[u][a.to] = min(d[u][a.to], (__int128)a.w);
        }
        for (int k = 0; k < n; ++k)
            for (int i = 0; i < n; ++i)
                if (d[i][k] < BIG)
                    for (int j = 0; j < n; ++j)
                        if (d[k][j] < BIG) d[i][j] = max(-BIG, min(d[i][j], d[i][k] + d[k][j]));
        for (int k = 0; k < n; ++k)
            if (d[k][k] < 0)
                for (int i = 0; i < n; ++i)
                    if (d[i][k] < BIG)
                        for (int j = 0; j < n; ++j)
                            if (d[k][j] < BIG) d[i][j] = -BIG;
        vector<vector<Weight>> res(n, vector<Weight>(n));
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                res[i][j] = d[i][j] == BIG ? INF : d[i][j] == -BIG ? NEG_INF : finite(d[i][j]);
        return res;
    }

    // 每条有向边表示 x[v] <= x[u]+w。返回任一组可行解，无解为 nullopt。
    optional<vector<Weight>> diff_constraints() const {
        // 所有点初值为 0，等价于增加一个超级源；直接扫描原邻接表。
        vector<__int128> d(n);
        for (int i = 0; i < n; ++i) {
            bool changed = false;
            for (int u = 0; u < n; ++u)
                for (auto e : adj[u]) {
                    if (d[e.to] <= d[u] + e.w) continue;
                    d[e.to] = d[u] + e.w;
                    changed = true;
                }
            if (!changed) break;
            if (i + 1 == n) return nullopt;
        }
        vector<Weight> h(n);
        for (int u = 0; u < n; ++u)
            h[u] = finite(d[u]);
        return h;
    }

    // Johnson，任意负环返回 nullopt；势能和重赋权后的有限距离也须可表示为 Weight。
    optional<vector<vector<Weight>>> johnson() const {
        auto h = diff_constraints();
        if (!h) return nullopt;
        Graph<true> g(n);
        for (int u = 0; u < n; ++u)
            for (auto a : adj[u])
                g.add_edge(u, a.to, finite((__int128)a.w + (*h)[u] - (*h)[a.to]));
        vector<vector<Weight>> res(n);
        for (int u = 0; u < n; ++u) {
            res[u] = g.dijkstra(u);
            for (int v = 0; v < n; ++v)
                if (res[u][v] != INF) res[u][v] = finite((__int128)res[u][v] - (*h)[u] + (*h)[v]);
        }
        return res;
    }

    // 取从 s 可达的全部紧边，保留原点编号。可达负环或紧边中有零权和环时返回 nullopt。
    optional<Graph<true>> shortest_path_dag(int s) const {
        auto p = weighted_paths(s);
        if (p.negative_cycle) return nullopt;
        Graph<true> g(n);
        for (int u = 0; u < n; ++u)
            if (p.dist[u] != INF)
                for (auto a : adj[u])
                    if ((__int128)p.dist[u] + a.w == p.dist[a.to]) g.add_edge(u, a.to, a.w);
        if (!g.is_dag()) return nullopt;
        return g;
    }

    // 非负权最小环。允许自环和重边形成的二元环；逐边屏蔽后跑最短路。
    optional<Weight> min_cycle() const {
        __int128 best = BIG;
        for (int id = 0; id < (int)edges.size(); ++id) {
            auto [u, v, w] = edges[id];
            assert(w >= 0);
            Weight back = dijkstra_paths(v, id).dist[u];
            if (back != INF) best = min(best, (__int128)w + back);
        }
        if (best == BIG) return nullopt;
        return finite(best);
    }

    // 前 k 短游走，可重复点边，等长按条数计，s=t 含空游走。非负权，O(km log(km+2))。
    vector<Weight> k_shortest_paths(int s, int t, int k) const {
        assert(k >= 0 && 0 <= s && s < n && 0 <= t && t < n);
        using Item = pair<Weight, int>;
        priority_queue<Item, vector<Item>, greater<Item>> q;
        vector<int> pops(n);
        vector<Weight> ans;
        q.emplace(0, s);
        while (!q.empty() && (int)ans.size() < k) {
            auto [d, u] = q.top();
            q.pop();
            if (pops[u] == k) continue;
            ++pops[u];
            if (u == t) ans.push_back(d);
            for (auto a : adj[u])
                if (pops[a.to] < k) {
                    assert(a.w >= 0);
                    if ((__int128)d + a.w < INF) q.emplace(d + a.w, a.to);
                }
        }
        return ans;
    }

    // ---------------- 生成树与重构树 ----------------
    // 生成树。前三种 MST 算法返回最小生成森林，id 按原图加边顺序编号。
    struct Forest {
        Weight cost;
        vector<int> id;
        int components;
    };

    struct UnionFind {
        vector<int> p;

        explicit UnionFind(int n) : p(n, -1) {}

        int find(int x) { return p[x] < 0 ? x : p[x] = find(p[x]); }

        bool join(int x, int y) {
            x = find(x);
            y = find(y);
            if (x == y) return false;
            if (p[x] > p[y]) swap(x, y);
            p[x] += p[y];
            p[y] = x;
            return true;
        }
    };

    vector<int> edge_order() const {
        vector<int> ids(edges.size());
        iota(ids.begin(), ids.end(), 0);
        sort(ids.begin(), ids.end(), [&](int i, int j) { return edges[i].w < edges[j].w; });
        return ids;
    }

    Forest mst_kruskal() const {
        static_assert(!Directed, "Kruskal needs an undirected graph");
        Forest forest{0, {}, n};
        UnionFind dsu(n);
        __int128 cost = 0;
        for (int id : edge_order()) {
            auto e = edges[id];
            if (!dsu.join(e.u, e.v)) continue;
            forest.id.push_back(id);
            cost += e.w;
            --forest.components;
        }
        forest.cost = finite(cost);
        return forest;
    }

    Forest mst_prim() const {
        static_assert(!Directed, "Prim needs an undirected graph");
        using Item = tuple<Weight, int, int>;
        priority_queue<Item, vector<Item>, greater<Item>> heap;
        vector<char> used(n);
        Forest forest{0, {}, 0};
        __int128 cost = 0;
        for (int s = 0; s < n; ++s)
            if (!used[s]) {
                ++forest.components;
                heap.emplace(0, s, -1);
                while (!heap.empty()) {
                    auto [w, u, id] = heap.top();
                    heap.pop();
                    if (used[u]) continue;
                    used[u] = true;
                    cost += w;
                    if (id != -1) forest.id.push_back(id);
                    for (auto a : adj[u])
                        if (!used[a.to]) heap.emplace(a.w, a.to, a.id);
                }
            }
        forest.cost = finite(cost);
        return forest;
    }

    Forest mst_boruvka() const {
        static_assert(!Directed, "Boruvka needs an undirected graph");
        Forest forest{0, {}, n};
        UnionFind dsu(n);
        __int128 cost = 0;
        while (true) {
            vector<int> best(n, -1);
            for (int i = 0; i < (int)edges.size(); ++i) {
                auto [u, v, w] = edges[i];
                u = dsu.find(u);
                v = dsu.find(v);
                if (u == v) continue;
                for (int x : {u, v})
                    if (best[x] < 0 || w < edges[best[x]].w) best[x] = i;
            }
            int previous_count = forest.components;
            for (int i : best)
                if (i != -1 && dsu.join(edges[i].u, edges[i].v)) {
                    --forest.components;
                    forest.id.push_back(i);
                    cost += edges[i].w;
                }
            if (previous_count == forest.components) break;
        }
        forest.cost = finite(cost);
        return forest;
    }

    // 严格次小生成树权值，图不连通或所有生成树等权时为 nullopt。O((n+m) log(n+m))。
    optional<Weight> second_mst() const {
        auto mst = mst_kruskal();
        if (mst.components != 1) return nullopt;
        Graph tree(n);
        vector<char> used(edges.size());
        for (int id : mst.id) {
            auto e = edges[id];
            tree.add_edge(e.u, e.v, e.w);
            used[id] = true;
        }

        // 加入一个非树边后只能删掉环中的一条树边。若环上最大权等于新边权，
        // 必须改删严格次大者，才能使生成树总权严格增加。
        struct MaxTwo {
            __int128 hi = -BIG, lo = -BIG;

            void add(__int128 x) {
                if (x > hi) {
                    lo = hi;
                    hi = x;
                } else if (x < hi)
                    lo = max(lo, x);
            }

            void merge(MaxTwo x) {
                add(x.hi);
                add(x.lo);
            }
        };

        int levels = 1;
        while ((1LL << levels) <= n)
            ++levels;
        vector<vector<int>> up(levels, vector<int>(n));
        vector<vector<MaxTwo>> maxima(levels, vector<MaxTwo>(n));
        vector<int> depth(n, -1), q{0};
        depth[0] = 0;
        for (size_t i = 0; i < q.size(); ++i) {
            int u = q[i];
            for (auto a : tree.adj[u])
                if (depth[a.to] < 0) {
                    up[0][a.to] = u;
                    maxima[0][a.to].add(a.w);
                    depth[a.to] = depth[u] + 1;
                    q.push_back(a.to);
                }
        }
        for (int k = 1; k < levels; ++k)
            for (int u = 0; u < n; ++u) {
                int mid = up[k - 1][u];
                up[k][u] = up[k - 1][mid];
                maxima[k][u] = maxima[k - 1][u];
                maxima[k][u].merge(maxima[k - 1][mid]);
            }
        __int128 best = BIG;
        for (int id = 0; id < (int)edges.size(); ++id)
            if (!used[id]) {
                auto [u, v, w] = edges[id];
                MaxTwo path_maxima;
                if (depth[u] < depth[v]) swap(u, v);
                int diff = depth[u] - depth[v];
                for (int k = 0; k < levels; ++k)
                    if ((diff >> k) & 1) {
                        path_maxima.merge(maxima[k][u]);
                        u = up[k][u];
                    }
                if (u != v) {
                    for (int k = levels - 1; k >= 0; --k)
                        if (up[k][u] != up[k][v]) {
                            path_maxima.merge(maxima[k][u]);
                            path_maxima.merge(maxima[k][v]);
                            u = up[k][u];
                            v = up[k][v];
                        }
                    path_maxima.merge(maxima[0][u]);
                    path_maxima.merge(maxima[0][v]);
                }
                auto removed = w == path_maxima.hi ? path_maxima.lo : path_maxima.hi;
                if (removed != -BIG) best = min(best, (__int128)mst.cost + w - removed);
            }
        if (best == BIG) return nullopt;
        return finite(best);
    }

    // Kruskal 重构森林。叶子 0..n-1，后建点为合并点，weight 为该次合并的边权。
    // parent[root]=-1，child 按左右孩子编号存储，叶子的两个孩子均为 -1。
    struct Reconstruction {
        vector<int> parent;
        vector<array<int, 2>> child;
        vector<Weight> weight;
    };

    Reconstruction kruskal_rebuild_tree() const {
        static_assert(!Directed, "Kruskal reconstruction needs an undirected graph");
        Reconstruction r{vector<int>(n, -1), vector<array<int, 2>>(n, {-1, -1}), vector<Weight>(n)};
        UnionFind uf(n);
        vector<int> root(n);
        iota(root.begin(), root.end(), 0);
        for (int id : edge_order()) {
            auto [u, v, w] = edges[id];
            u = uf.find(u);
            v = uf.find(v);
            if (u == v) continue;
            int a = root[u], b = root[v], p = r.parent.size();
            r.parent[a] = r.parent[b] = p;
            r.parent.push_back(-1);
            r.child.push_back({a, b});
            r.weight.push_back(w);
            uf.join(u, v);
            root[uf.find(u)] = p;
        }
        return r;
    }

    // 矩阵树定理，无向多重图（忽略自环与边权），按给定质数取模。O(n^3)。
    int count_spanning_trees(int mod = 1000000007) const {
        static_assert(!Directed, "this Laplacian counts undirected spanning trees");
        assert(mod >= 2);
        if (!n) return 0;
        int k = n - 1;
        vector<vector<Weight>> a(k, vector<Weight>(k));
        for (auto e : edges)
            if (e.u != e.v) {
                if (e.u < k) ++a[e.u][e.u];
                if (e.v < k) ++a[e.v][e.v];
                if (e.u < k && e.v < k) {
                    --a[e.u][e.v];
                    --a[e.v][e.u];
                }
            }
        for (auto& row : a)
            for (auto& x : row)
                x = (x % mod + mod) % mod;
        Weight ans = 1;
        for (int c = 0; c < k; ++c) {
            int pivot = c;
            while (pivot < k && !a[pivot][c])
                ++pivot;
            if (pivot == k) return 0;
            if (pivot != c) {
                swap(a[pivot], a[c]);
                ans = mod - ans;
            }
            Weight base = a[c][c], inv = 1;
            ans = ans * base % mod;
            for (int e = mod - 2; e; e >>= 1) {
                if (e & 1) inv = inv * base % mod;
                base = base * base % mod;
            }
            for (int j = c + 1; j < k; ++j) {
                Weight z = a[j][c] * inv % mod;
                for (int t = c; t < k; ++t)
                    a[j][t] = (a[j][t] - z * a[c][t] % mod + mod) % mod;
            }
        }
        return (int)ans;
    }

    // ---------------- 遍历、拓扑序与连通性 ----------------
    // Kahn 拓扑序。有环返回空序列；普通版本 O(n+m)，字典序版本 O(m+n log n)。
    vector<int> kahn(int order) const {
        static_assert(Directed, "topological sorting needs a directed graph");
        vector<int> d = indegree, result, q;
        size_t head = 0;
        auto cmp = [order](int u, int v) {
            return order < 0 ? u > v : u < v;
        };
        auto push = [&](int u) {
            q.push_back(u);
            if (order) push_heap(q.begin(), q.end(), cmp);
        };
        for (int u = 0; u < n; ++u)
            if (!d[u]) push(u);
        while (head < q.size()) {
            int u;
            if (order) {
                pop_heap(q.begin(), q.end(), cmp);
                u = q.back();
                q.pop_back();
            } else
                u = q[head++];
            result.push_back(u);
            for (auto a : adj[u])
                if (--d[a.to] == 0) push(a.to);
        }
        if ((int)result.size() < n) result.clear();
        return result;
    }

    vector<int> topo_sort() const { return kahn(0); }

    vector<int> lex_min_topo_sort() const { return kahn(-1); }

    vector<int> lex_max_topo_sort() const { return kahn(1); }

    bool is_dag() const {
        if constexpr (Directed)
            return (int)topo_sort().size() == n;
        else
            return false;
    }

    // Hierholzer，返回经过的点序列（回路首尾相同），不计孤点。无解或零点图返回空。
    // 有点无边时返回 {0}。is_semi_eulerian 表示存在欧拉迹，包含欧拉回路。
    vector<int> euler_path(bool circuit = false) const {
        if (!n) return {};
        int s = 0, start = -1, finish = -1, odd = 0;
        for (int u = 0; u < n; ++u) {
            if (out_deg(u)) s = u;
            if constexpr (Directed) {
                int d = out_deg(u) - in_deg(u);
                if (!d) continue;
                if (d == 1 && start == -1)
                    start = u;
                else if (d == -1 && finish == -1)
                    finish = u;
                else
                    return {};
            } else if (deg(u) & 1) {
                start = u;
                ++odd;
            }
        }
        if constexpr (Directed) {
            if ((start == -1) != (finish == -1) || (circuit && start != -1)) return {};
        } else if (odd && (circuit || odd != 2))
            return {};
        if (start != -1) s = start;
        vector<int> pos(n), st{s}, path;
        vector<char> used(edges.size());
        while (!st.empty()) {
            int u = st.back(), &i = pos[u];
            while (i < (int)adj[u].size() && used[adj[u][i].id])
                ++i;
            if (i == (int)adj[u].size()) {
                path.push_back(u);
                st.pop_back();
            } else {
                auto a = adj[u][i++];
                used[a.id] = true;
                st.push_back(a.to);
            }
        }
        if (path.size() != edges.size() + 1) return {};
        std::reverse(path.begin(), path.end());
        return path;
    }

    vector<int> euler_circuit() const { return euler_path(true); }

    bool is_eulerian() const { return !euler_circuit().empty(); }

    bool is_semi_eulerian() const { return !euler_path().empty(); }

    // 哈密顿路径。circuit=true 求从 0 出发的回路（末项再列 0）；无解为空。
    // 状压记录每个子集可行的终点，O(n*2^n) 时间、O(2^n) 空间，限定 n<=24。
    vector<int> hamilton_path(bool circuit = false) const {
        if (n == 0) return {};
        if (n > 24) throw length_error("hamilton_path requires n <= 24");
        vector<unsigned> pred(n);
        int cross = 0;
        for (int u = 0; u < n; ++u)
            for (auto a : adj[u])
                pred[a.to] |= 1u << u;
        if (circuit && !Directed && n == 2) {
            for (auto e : edges)
                if (e.u != e.v) ++cross;
            if (cross < 2) return {};
        }
        unsigned full = (1u << n) - 1;
        vector<unsigned> ends(full + 1);
        for (unsigned mask = 1; mask <= full; ++mask) {
            if (circuit && !(mask & 1)) continue;
            for (unsigned rem = mask; rem; rem &= rem - 1) {
                int u = __builtin_ctz(rem);
                unsigned bit = 1u << u, sub = mask ^ bit;
                if (!sub || (ends[sub] & pred[u])) ends[mask] |= bit;
            }
        }
        unsigned candidates = ends[full] & (circuit ? pred[0] : full);
        if (!candidates) return {};
        int u = __builtin_ctz(candidates);
        vector<int> result;
        for (unsigned mask = full; mask;) {
            result.push_back(u);
            mask ^= 1u << u;
            if (mask) u = __builtin_ctz(ends[mask] & pred[u]);
        }
        std::reverse(result.begin(), result.end());
        if (circuit) result.push_back(0);
        return result;
    }

    // 连通性。按邻接表顺序建 DFS 森林，u 的子树占 order[tin[u]..end[u])。
    struct DfsForest {
        vector<int> order, finish, tin, end, parent, parent_edge;
    };

    DfsForest dfs_forest(int start = -1) const {
        DfsForest d;
        d.tin.assign(n, -1);
        d.end.resize(n);
        d.parent.assign(n, -1);
        d.parent_edge.assign(n, -1);
        vector<int> stack, next(n);
        auto enter = [&](int u) {
            d.tin[u] = (int)d.order.size();
            d.order.push_back(u);
            stack.push_back(u);
        };
        for (int r = start < 0 ? 0 : start; r < (start < 0 ? n : start + 1); ++r) {
            if (d.tin[r] != -1) continue;
            enter(r);
            while (!stack.empty()) {
                int u = stack.back();
                if (next[u] == (int)adj[u].size()) {
                    d.finish.push_back(u);
                    d.end[u] = (int)d.order.size();
                    stack.pop_back();
                    continue;
                }
                auto a = adj[u][next[u]++];
                if (d.tin[a.to] != -1) continue;
                d.parent[a.to] = u;
                d.parent_edge[a.to] = a.id;
                enter(a.to);
            }
        }
        return d;
    }

    // 分量编号从 0 连续递增。有向图返回弱连通分量。
    vector<int> connected_components() const {
        // 有向图仅补充反向端点的 CSR 索引，不复制权值和边表。
        vector<int> begin, in;
        if constexpr (Directed) {
            begin.resize(n + 1);
            in.resize(edges.size());
            partial_sum(indegree.begin(), indegree.end(), begin.begin());
            begin[n] = edges.size();
            for (auto e : edges)
                in[--begin[e.v]] = e.u;
        }
        vector<int> id(n, -1), q;
        int count = 0;
        auto visit = [&](int v) {
            if (id[v] < 0) {
                id[v] = count;
                q.push_back(v);
            }
        };
        for (int s = 0; s < n; ++s)
            if (id[s] < 0) {
                q.clear();
                visit(s);
                for (size_t i = 0; i < q.size(); ++i) {
                    int u = q[i];
                    for (auto e : adj[u])
                        visit(e.to);
                    if constexpr (Directed)
                        for (int j = begin[u]; j < begin[u + 1]; ++j)
                            visit(in[j]);
                }
                ++count;
            }
        return id;
    }

    // 迭代 Tarjan，O(n+m) 时间，O(n) 辅助空间。跨分量边 u -> v 满足 id[u] < id[v]。
    vector<int> scc() const {
        if constexpr (!Directed) return connected_components();
        vector<int> dfn(n, -1), low(n), id(n, -1), component_stack;

        struct Frame {
            int u, next;
        };

        vector<Frame> dfs_stack;
        int timer = 0, count = 0;
        auto enter = [&](int u) {
            dfn[u] = low[u] = timer++;
            component_stack.push_back(u);
            dfs_stack.push_back({u, 0});
        };
        for (int s = 0; s < n; ++s)
            if (dfn[s] < 0) {
                enter(s);
                while (!dfs_stack.empty()) {
                    int u = dfs_stack.back().u;
                    // id[v] 仅在出分量栈时写入；已发现且 id[v]<0 的点仍在栈中。
                    int& i = dfs_stack.back().next;
                    if (i < (int)adj[u].size()) {
                        int v = adj[u][i++].to;
                        if (dfn[v] < 0)
                            enter(v);
                        else if (id[v] < 0)
                            low[u] = min(low[u], dfn[v]);
                        continue;
                    }
                    dfs_stack.pop_back();
                    if (!dfs_stack.empty()) {
                        int p = dfs_stack.back().u;
                        low[p] = min(low[p], low[u]);
                    }
                    if (low[u] != dfn[u]) continue;
                    int v;
                    do {
                        v = component_stack.back();
                        component_stack.pop_back();
                        id[v] = count;
                    } while (v != u);
                    ++count;
                }
            }
        for (int& c : id)
            c = count - 1 - c;
        return id;
    }

    // 空图无连通分量，返回 false。有向图传 strong=true 检查强连通。
    bool is_connected(bool strong = false) const {
        if (!n) return false;
        auto id = Directed && strong ? scc() : connected_components();
        return *max_element(id.begin(), id.end()) == 0;
    }

    // 缩点后编号与 scc() 一致，保留分量间的平行边及边权。
    Graph<true> condense_scc() const {
        auto id = scc();
        Graph<true> dag(n ? 1 + *max_element(id.begin(), id.end()) : 0);
        for (auto e : edges)
            if (id[e.u] != id[e.v]) dag.add_edge(id[e.u], id[e.v], e.w);
        return dag;
    }

    // 2-SAT 蕴含图有 2*k 个点，2*i 表示变量 i 为假，2*i+1 表示为真。
    // 加入子句 (a 或 b)，a、b 均使用上述文字编号。
    void add_clause(int a, int b) {
        static_assert(Directed, "2-SAT requires a directed implication graph");
        add_edge(a ^ 1, b);
        add_edge(b ^ 1, a);
    }

    // O(n+m)。有解返回每个变量的 0/1 取值，无解返回 nullopt。
    optional<vector<int>> two_sat() const {
        static_assert(Directed, "2-SAT requires a directed implication graph");
        assert(n % 2 == 0);
        auto id = scc();
        vector<int> value(n / 2);
        for (int i = 0; i < n; i += 2) {
            if (id[i] == id[i + 1]) return nullopt;
            value[i / 2] = id[i] < id[i + 1];
        }
        return value;
    }

    // 忽略边的方向，按保留自环和重边的无向图判断。O(n+m)。
    bool is_forest() const {
        auto id = connected_components();
        int count = n ? 1 + *max_element(id.begin(), id.end()) : 0;
        return edges.size() == size_t(n - count);
    }

    bool is_tree() const { return n && edges.size() == size_t(n - 1) && is_connected(); }

    // 环以首尾相同的点序列表示，自环返回 {u,u}。O(n+m)。
    vector<int> find_cycle() const {
        auto d = dfs_forest();
        for (int u : d.order)
            for (auto a : adj[u]) {
                if (!Directed && a.id == d.parent_edge[u]) continue;
                int v = a.to;
                if (d.tin[v] > d.tin[u] || d.tin[u] >= d.end[v]) continue;
                vector<int> cycle{u};
                while (cycle.back() != v)
                    cycle.push_back(d.parent[cycle.back()]);
                std::reverse(cycle.begin(), cycle.end());
                cycle.push_back(v);
                return cycle;
            }
        return {};
    }

    bool has_cycle() const { return !find_cycle().empty(); }

    // 二分染色与奇环按无向邻接关系计算。返回 {颜色, 空} 或 {空, 奇环}。
    pair<vector<int>, vector<int>> bipartition() const {
        if constexpr (Directed) return to_undirected().bipartition();
        vector<int> color(n, -1), parent(n, -1), q;
        for (int r = 0; r < n; ++r)
            if (color[r] < 0) {
                color[r] = 0;
                q.assign(1, r);
                for (size_t i = 0; i < q.size(); ++i) {
                    int u = q[i];
                    for (auto a : adj[u]) {
                        int v = a.to;
                        if (color[v] < 0) {
                            color[v] = color[u] ^ 1;
                            parent[v] = u;
                            q.push_back(v);
                        } else if (color[u] == color[v]) {
                            // BFS 边的两端最多相差一层，同色时两端必在同一层。
                            vector<int> left{u}, right{v};
                            while (left.back() != right.back()) {
                                left.push_back(parent[left.back()]);
                                right.push_back(parent[right.back()]);
                            }
                            right.pop_back();
                            left.insert(left.end(), right.rbegin(), right.rend());
                            left.push_back(u);
                            return {{}, left};
                        }
                    }
                }
            }
        return {color, {}};
    }

    vector<int> get_bipartite_color() const { return bipartition().first; }

    bool is_bipartite() const { return bipartition().second.empty(); }

    vector<int> find_odd_cycle() const { return bipartition().second; }

    // 无向图 low-link，O(n+m)。按边编号识别父边，支持重边。
    // 自环不影响点双分量，孤点各自构成单点分量。bridges 存原边编号。
    struct LowLink {
        vector<int> bridges, cuts;
        vector<vector<int>> blocks;
    };

    // 仅求桥或割点时跳过点双列表的构造，链形图可省去 n-1 次小块分配。
    LowLink low_link(bool collect_blocks = true) const {
        static_assert(!Directed, "low-link requires an undirected graph");
        auto d = dfs_forest();
        vector<int> low = d.tin, children(n), block(collect_blocks ? n : 0, -1);
        vector<char> cut(n);
        LowLink result;
        for (int u : d.finish) {
            int p = d.parent[u];
            for (auto a : adj[u])
                if (a.id != d.parent_edge[u]) low[u] = min(low[u], d.tin[a.to]);
            if (p < 0) continue;
            ++children[p];
            low[p] = min(low[p], low[u]);
            if (low[u] > d.tin[p]) result.bridges.push_back(d.parent_edge[u]);
            if (low[u] >= d.tin[p]) cut[p] = true;
        }
        for (int u : d.order) {
            int p = d.parent[u];
            if (p < 0) {
                cut[u] = children[u] >= 2;
                if (collect_blocks && !children[u]) result.blocks.push_back({u});
            } else if (collect_blocks) {
                if (low[u] >= d.tin[p]) {
                    block[u] = (int)result.blocks.size();
                    result.blocks.push_back({p});
                } else
                    block[u] = block[p];
                result.blocks[block[u]].push_back(u);
            }
        }
        for (int u = 0; u < n; ++u)
            if (cut[u]) result.cuts.push_back(u);
        return result;
    }

    vector<int> bridges() const { return low_link(false).bridges; }

    vector<int> articulation_points() const { return low_link(false).cuts; }

    vector<vector<int>> vbcc() const { return low_link().blocks; }

    // 点双连通要求至少三个点；单个点构成无桥连通图。
    bool is_biconnected() const { return n >= 3 && is_connected() && articulation_points().empty(); }

    bool is_edge_biconnected() const { return is_connected() && bridges().empty(); }

    vector<int> ebcc() const {
        vector<char> bridge(edges.size());
        for (int e : bridges())
            bridge[e] = true;
        vector<int> id(n, -1), stack;
        int count = 0;
        for (int r = 0; r < n; ++r)
            if (id[r] < 0) {
                id[r] = count++;
                stack.push_back(r);
                while (!stack.empty()) {
                    int u = stack.back();
                    stack.pop_back();
                    for (auto a : adj[u])
                        if (!bridge[a.id] && id[a.to] < 0) {
                            id[a.to] = id[r];
                            stack.push_back(a.to);
                        }
                }
            }
        return id;
    }

    Graph<false> condense_ebcc() const {
        auto id = ebcc();
        Graph<false> forest(n ? 1 + *max_element(id.begin(), id.end()) : 0);
        for (auto e : edges)
            if (id[e.u] != id[e.v]) forest.add_edge(id[e.u], id[e.v], e.w);
        return forest;
    }

    // 圆点是原图的 0..n-1，方点 n+i 对应 vbcc()[i]。包含单点分量的方点。
    Graph<false> build_block_cut_tree() const {
        auto blocks = vbcc();
        Graph<false> forest(n + (int)blocks.size());
        for (int i = 0; i < (int)blocks.size(); ++i)
            for (int u : blocks[i])
                forest.add_edge(n + i, u);
        return forest;
    }

    // 点双连通无向图的开耳分解，O(n+m)。每只耳用经过的点序列表示。
    // 首只耳是环，随后每只耳的两个端点均已出现。忽略自环，无解返回 nullopt。
    optional<vector<vector<int>>> ear_decomposition() const {
        if (!is_biconnected()) return nullopt;
        auto d = dfs_forest();
        vector<char> used(n);
        vector<vector<int>> ears;
        for (int u : d.order) {
            used[u] = true;
            for (auto a : adj[u]) {
                int v = a.to;
                if (d.tin[v] <= d.tin[u] || a.id == d.parent_edge[v]) continue;
                vector<int> ear{u, v};
                while (!used[v]) {
                    used[v] = true;
                    v = d.parent[v];
                    ear.push_back(v);
                }
                ears.push_back(std::move(ear));
            }
        }
        return ears;
    }

    // 支配树 Lengauer-Tarjan，O((n+m) log n)。返回直接支配点，根为自身，不可达为 -1。
    vector<int> build_dominator_tree(int s) const {
        static_assert(Directed, "dominators require a directed graph");
        assert(0 <= s && s < n);
        auto d = dfs_forest(s);
        int k = (int)d.order.size();
        vector<vector<int>> pred(k), bucket(k);
        for (int u : d.order)
            for (auto a : adj[u])
                pred[d.tin[a.to]].push_back(d.tin[u]);
        vector<int> semi(k), best(k), ancestor(k, -1), idom(k), path;
        iota(semi.begin(), semi.end(), 0);
        best = semi;
        // 数组下标均为 DFS 序。eval(v) 压缩祖先路径，并返回路径上 semi 最小的点。
        auto eval = [&](int v) {
            path.clear();
            for (int x = v; ancestor[x] >= 0 && ancestor[ancestor[x]] >= 0; x = ancestor[x])
                path.push_back(x);
            for (auto it = path.rbegin(); it != path.rend(); ++it) {
                int x = *it, p = ancestor[x];
                if (semi[best[p]] < semi[best[x]]) best[x] = best[p];
                ancestor[x] = ancestor[p];
            }
            return best[v];
        };
        // 逆序确定半支配点，等父边连入并查集后再求 bucket 中的候选直接支配点。
        for (int w = k - 1; w > 0; --w) {
            for (int v : pred[w])
                semi[w] = min(semi[w], semi[eval(v)]);
            bucket[semi[w]].push_back(w);
            int p = d.tin[d.parent[d.order[w]]];
            ancestor[w] = p;
            for (int v : bucket[p]) {
                int u = eval(v);
                idom[v] = semi[u] < semi[v] ? u : p;
            }
            bucket[p].clear();
        }
        vector<int> answer(n, -1);
        answer[s] = s;
        for (int i = 1; i < k; ++i) {
            if (idom[i] != semi[i]) idom[i] = idom[idom[i]];
            answer[d.order[i]] = d.order[idom[i]];
        }
        return answer;
    }

    // ---------------- 特殊图与短环计数 ----------------
    // 特殊图。取底层简单无向图的邻接表，去掉自环并合并重边，O(n+m)。
    vector<vector<int>> simple_neighbors() const {
        static_assert(!Directed, "requires an undirected graph");
        vector<vector<int>> g(n);
        vector<int> seen(n, -1);
        for (int u = 0; u < n; ++u)
            for (auto a : adj[u])
                if (a.to != u && seen[a.to] != u) {
                    seen[a.to] = u;
                    g[u].push_back(a.to);
                }
        return g;
    }

    // MCS 构造并验证完美消除序列，O(n+m)。
    // 若底层简单图不是弦图，返回 nullopt。
    optional<vector<int>> chordal_peo() const {
        auto g = simple_neighbors();
        vector<int> peo(n), rank(n, -1), count(n);
        vector<vector<int>> bucket(n + 1), children(n);
        for (int u = 0; u < n; ++u)
            bucket[0].push_back(u);
        int mx = 0;
        for (int i = n - 1; i >= 0;) {
            while (bucket[mx].empty())
                --mx;
            int u = bucket[mx].back();
            bucket[mx].pop_back();
            if (rank[u] != -1 || count[u] != mx) continue;
            rank[u] = i;
            peo[i--] = u;
            for (int v : g[u])
                if (rank[v] < 0) {
                    bucket[++count[v]].push_back(v);
                    mx = max(mx, count[v]);
                }
        }
        for (int u = 0; u < n; ++u) {
            int p = -1;
            for (int v : g[u])
                if (rank[v] > rank[u] && (p < 0 || rank[v] < rank[p])) p = v;
            if (p >= 0) children[p].push_back(u);
        }
        vector<int> seen(n, -1);
        for (int p = 0; p < n; ++p) {
            for (int v : g[p])
                seen[v] = p;
            for (int u : children[p])
                for (int v : g[u])
                    if (v != p && rank[v] > rank[u] && seen[v] != p) return nullopt;
        }
        return peo;
    }

    bool is_chordal() const { return chordal_peo().has_value(); }

    // 有向图要求每个点恰有一个后继；无向图要求每个分量恰有一个环。
    // 自环和两条平行边都可以构成环。判定与分解均为 O(n+m)。
    bool is_functional() const {
        if constexpr (Directed) {
            for (auto& arcs : adj)
                if (arcs.size() != 1) return false;
        } else {
            auto id = connected_components();
            vector<int> balance(n);
            for (int c : id)
                --balance[c];
            for (auto e : edges)
                ++balance[id[e.u]];
            for (int x : balance)
                if (x) return false;
        }
        return true;
    }

    struct FunctionalDecomposition {
        vector<vector<int>> cycles;  // 环上各点按环的次序排列，末尾不重复起点
        vector<int> id, root, depth; // 所在分量、进入环的点、到环的边数
    };

    optional<FunctionalDecomposition> decompose_functional_graph() const {
        if (!is_functional()) return nullopt;
        vector<int> degree(n), peel, next(n, -1);
        for (int u = 0; u < n; ++u) {
            degree[u] = Directed ? in_deg(u) : (int)adj[u].size();
            if (degree[u] == (Directed ? 0 : 1)) peel.push_back(u);
        }
        for (size_t i = 0; i < peel.size(); ++i) {
            int u = peel[i];
            degree[u] = -1;
            for (auto a : adj[u])
                if (degree[a.to] >= 0) {
                    next[u] = a.to;
                    if (--degree[a.to] == (Directed ? 0 : 1)) peel.push_back(a.to);
                }
        }
        FunctionalDecomposition f;
        f.id.assign(n, -1);
        f.root.resize(n);
        f.depth.assign(n, 0);
        for (int s = 0; s < n; ++s)
            if (degree[s] >= 0 && f.id[s] < 0) {
                vector<int> cycle;
                int u = s, incoming = -1;
                do {
                    f.id[u] = (int)f.cycles.size();
                    f.root[u] = u;
                    cycle.push_back(u);
                    for (auto a : adj[u])
                        if (degree[a.to] >= 0 && (Directed || a.id != incoming)) {
                            u = a.to;
                            incoming = a.id;
                            break;
                        }
                } while (u != s);
                f.cycles.push_back(std::move(cycle));
            }
        for (auto it = peel.rbegin(); it != peel.rend(); ++it) {
            int u = *it, v = next[u];
            f.id[u] = f.id[v];
            f.root[u] = f.root[v];
            f.depth[u] = f.depth[v] + 1;
        }
        return f;
    }

    // 统计底层简单图的三元环、四元环，每个无向环只计一次。
    // 按照度数定向，两种计数的时间复杂度均为 O(n + m sqrt(m))。
    long long count_triangles() const {
        auto g = simple_neighbors();
        vector<vector<int>> out(n);
        for (int u = 0; u < n; ++u)
            for (int v : g[u])
                if (make_pair(g[u].size(), u) < make_pair(g[v].size(), v)) out[u].push_back(v);
        long long answer = 0;
        vector<int> seen(n, -1);
        for (int u = 0; u < n; ++u) {
            for (int v : out[u])
                seen[v] = u;
            for (int v : out[u])
                for (int w : out[v])
                    answer += seen[w] == u;
        }
        return answer;
    }

    long long count_4_cycles() const {
        auto g = simple_neighbors();
        vector<int> paths(n), touched;
        long long answer = 0;
        auto below = [&](int a, int b) {
            return make_pair(g[a].size(), a) < make_pair(g[b].size(), b);
        };
        for (int u = 0; u < n; ++u) {
            for (int v : g[u])
                if (below(v, u))
                    for (int w : g[v])
                        if (below(w, u)) {
                            if (!paths[w]) touched.push_back(w);
                            answer += paths[w]++;
                        }
            for (int w : touched)
                paths[w] = 0;
            touched.clear();
        }
        return answer;
    }

    // 自反传递闭包。用 reach[u][v/64] >> (v%64) & 1 查询 u 能否到达 v。
    // 时间 O(n^2 ceil(n/64) + m)，空间 O(n ceil(n/64)) 个机器字。
    vector<vector<unsigned long long>> transitive_closure() const {
        int words = n / 64 + (n % 64 != 0);
        vector<vector<unsigned long long>> reach(n, vector<unsigned long long>(words));
        for (int u = 0; u < n; ++u) {
            reach[u][u / 64] |= 1ULL << (u % 64);
            for (auto a : adj[u])
                reach[u][a.to / 64] |= 1ULL << (a.to % 64);
        }
        for (int k = 0; k < n; ++k)
            for (int u = 0; u < n; ++u)
                if ((reach[u][k / 64] >> (k % 64)) & 1)
                    for (int i = 0; i < words; ++i)
                        reach[u][i] |= reach[k][i];
        return reach;
    }

    // ---------------- 网络流与割 ----------------
    // 网络流：w 为容量。cost 和 lower 按原边编号传入。容量之和须在 long long 内。
    // 接口每次从头求解，费用在 __int128 内计算。上下界、费用流只用于有向图。
    using FlowCost = __int128;

    // 相邻两个弧编号互为反向，推流时只改这一对弧，二者的容量和保持不变。
    struct Residual {
        struct RArc {
            int to;
            long long cap;
            FlowCost cost;
        };

        vector<RArc> a;
        vector<vector<int>> out;

        explicit Residual(int n) : out(n) {}

        int add(int u, int v, long long cap, FlowCost cost = 0) {
            assert(cap >= 0);
            int id = (int)a.size();
            out[u].push_back(id);
            a.push_back({v, cap, cost});
            out[v].push_back(id + 1);
            a.push_back({u, 0, -cost});
            return id;
        }

        void push(int id, long long f) {
            a[id].cap -= f;
            a[id ^ 1].cap += f;
        }

        vector<char> reachable(int s) const {
            vector<char> seen(out.size());
            vector<int> q{s};
            seen[s] = true;
            for (size_t i = 0; i < q.size(); ++i)
                for (int id : out[q[i]]) {
                    int v = a[id].to;
                    if (a[id].cap && !seen[v]) seen[v] = true, q.push_back(v);
                }
            return seen;
        }

        // 非递归 Dinic，O(V^2 E)。
        long long dinic(int s, int t, long long limit = LLONG_MAX) {
            assert(s != t && limit >= 0);
            long long total = 0;
            vector<int> level(out.size()), cur(out.size()), q, path;
            q.reserve(out.size());
            while (total < limit) {
                fill(level.begin(), level.end(), -1);
                fill(cur.begin(), cur.end(), 0);
                q.clear();
                q.push_back(s);
                level[s] = 0;
                for (size_t i = 0; i < q.size() && level[t] < 0; ++i) {
                    int u = q[i];
                    for (int id : out[u]) {
                        int v = a[id].to;
                        if (a[id].cap && level[v] < 0) level[v] = level[u] + 1, q.push_back(v);
                    }
                }
                if (level[t] < 0) break;
                int u = s;
                path.clear();
                while (total < limit) {
                    if (u == t) {
                        long long f = limit - total;
                        for (int id : path)
                            f = min(f, a[id].cap);
                        for (int id : path)
                            push(id, f);
                        total += f;
                        path.clear();
                        u = s;
                        continue;
                    }
                    int& i = cur[u];
                    while (i < (int)out[u].size()) {
                        int id = out[u][i];
                        if (a[id].cap && level[a[id].to] == level[u] + 1) break;
                        ++i;
                    }
                    if (i == (int)out[u].size()) {
                        level[u] = -1;
                        if (u == s) break;
                        u = a[path.back() ^ 1].to;
                        path.pop_back();
                    } else {
                        int id = out[u][i];
                        path.push_back(id);
                        u = a[id].to;
                    }
                }
            }
            return total;
        }

        // h 使所有残量边的约化费用非负。每次增广 O((V+E) log V)。
        vector<pair<long long, FlowCost>> slope(int s, int t, long long limit, vector<FlowCost>& h,
                                                FlowCost initial = 0) {
            const FlowCost big = FlowCost(1) << 120;
            vector<pair<long long, FlowCost>> curve{{0, initial}};
            FlowCost last_marginal = -big;
            while (curve.back().first < limit) {
                vector<FlowCost> dist(out.size(), big);
                vector<int> prev_edge(out.size(), -1);
                using Item = pair<FlowCost, int>;
                priority_queue<Item, vector<Item>, greater<Item>> heap;
                dist[s] = 0;
                heap.push({0, s});
                while (!heap.empty()) {
                    auto [du, u] = heap.top();
                    heap.pop();
                    if (du != dist[u]) continue;
                    if (u == t) break;
                    for (int id : out[u])
                        if (a[id].cap) {
                            int v = a[id].to;
                            FlowCost candidate = du + a[id].cost + h[u] - h[v];
                            if (candidate < dist[v]) {
                                dist[v] = candidate;
                                prev_edge[v] = id;
                                heap.push({candidate, v});
                            }
                        }
                }
                if (dist[t] == big) break;
                for (size_t i = 0; i < h.size(); ++i)
                    h[i] += min(dist[i], dist[t]);
                auto [value, cost] = curve.back();
                long long f = limit - value;
                for (int v = t; v != s; v = a[prev_edge[v] ^ 1].to)
                    f = min(f, a[prev_edge[v]].cap);
                for (int v = t; v != s; v = a[prev_edge[v] ^ 1].to)
                    push(prev_edge[v], f);
                FlowCost marginal = h[t] - h[s];
                if (marginal == last_marginal) curve.pop_back();
                curve.push_back({value + f, cost + f * marginal});
                last_marginal = marginal;
            }
            return curve;
        }
    };

    void check_flow_st(int s, int t) const { assert(0 <= s && s < n && 0 <= t && t < n && s != t); }

    Residual capacity_network() const {
        Residual r(n);
        r.a.reserve(edges.size() * (Directed ? 2 : 4));
        for (auto e : edges) {
            r.add(e.u, e.v, e.w);
            if constexpr (!Directed) r.add(e.v, e.u, e.w);
        }
        return r;
    }

    long long max_flow(int s, int t) const {
        check_flow_st(s, t);
        return capacity_network().dinic(s, t);
    }

    // {割值, 源侧标记}。
    pair<long long, vector<char>> min_cut(int s, int t) const {
        check_flow_st(s, t);
        auto r = capacity_network();
        long long f = r.dinic(s, t);
        return {f, r.reachable(s)};
    }

    struct BoundedFlow {
        long long value;
        FlowCost cost;
        vector<long long> flow;
    };

    // 负费用边先取上界。超源汇补足结点供需时，初始残量费用非负。
    // sign=1/-1 求非负 s-t 流的最大/最小值，0 求可行环流。
    optional<BoundedFlow> solve_bounds(const vector<long long>& lower, const vector<long long>& cost, int s,
                                       int t, int sign) const {
        static_assert(Directed, "bounds require a directed graph");
        assert(edges.size() == lower.size() && (cost.empty() || edges.size() == cost.size()));
        if (sign) check_flow_st(s, t);
        Residual r(n + 2);
        vector<long long> balance(n);
        FlowCost basecost = 0;
        for (int i = 0; i < (int)edges.size(); ++i) {
            auto e = edges[i];
            long long lo = lower[i], c = cost.empty() ? 0 : cost[i];
            assert(0 <= lo && lo <= e.w);
            int id = r.add(e.u, e.v, e.w - lo, c);
            long long f = lo;
            if (c < 0) r.push(id, e.w - lo), f = e.w;
            balance[e.u] -= f;
            balance[e.v] += f;
            basecost += FlowCost(f) * c;
        }
        int return_edge = sign ? r.add(t, s, LLONG_MAX) : -1;
        long long demand = 0;
        for (int v = 0; v < n; ++v) {
            if (balance[v] > 0) r.add(n, v, balance[v]), demand += balance[v];
            if (balance[v] < 0) r.add(v, n + 1, -balance[v]);
        }
        if (cost.empty()) {
            if (r.dinic(n, n + 1, demand) != demand) return nullopt;
        } else {
            vector<FlowCost> h(n + 2);
            auto res = r.slope(n, n + 1, demand, h, basecost).back();
            if (res.first != demand) return nullopt;
            basecost = res.second;
        }
        long long f = 0;
        if (sign) {
            // 超源、超汇与 t→s 的辅助边已经完成平衡，删去它们后只在原图上增广。
            f = r.a[return_edge ^ 1].cap;
            for (int id = return_edge; id < (int)r.a.size(); ++id)
                r.a[id].cap = 0;
            f += sign > 0 ? r.dinic(s, t, LLONG_MAX - f) : -r.dinic(t, s, f);
        }
        vector<long long> edge_flow = lower;
        for (int i = 0; i < (int)edge_flow.size(); ++i)
            edge_flow[i] += r.a[2 * i + 1].cap;
        return BoundedFlow{f, basecost, std::move(edge_flow)};
    }

    optional<BoundedFlow> bounded_feasible_flow(const vector<long long>& lower) const {
        return solve_bounds(lower, {}, -1, -1, 0);
    }

    optional<BoundedFlow> bounded_max_flow(int s, int t, const vector<long long>& lower) const {
        return solve_bounds(lower, {}, s, t, 1);
    }

    optional<BoundedFlow> bounded_min_flow(int s, int t, const vector<long long>& lower) const {
        return solve_bounds(lower, {}, s, t, -1);
    }

    optional<BoundedFlow> bounded_mcmf(const vector<long long>& lower, const vector<long long>& cost) const {
        return solve_bounds(lower, cost, -1, -1, 0);
    }

    // 允许负费用环。曲线从 (0, 最小费用环流的费用) 起；同一边际费用合并一段。
    vector<pair<long long, FlowCost>> min_cost_slope(int s, int t, const vector<long long>& cost,
                                                     long long limit = LLONG_MAX) const {
        static_assert(Directed, "cost flow requires a directed graph");
        check_flow_st(s, t);
        assert(edges.size() == cost.size() && limit >= 0);
        // 先优化流量为 0 的环流，再在其残量网络上用势能增广。
        // 非负费用时零流已经最优，可以直接从空残量流开始。
        if (none_of(cost.begin(), cost.end(), [](long long c) { return c < 0; })) {
            Residual network(n);
            network.a.reserve(2 * edges.size());
            for (int i = 0; i < (int)edges.size(); ++i) {
                auto e = edges[i];
                network.add(e.u, e.v, e.w, cost[i]);
            }
            vector<FlowCost> potential(n);
            return network.slope(s, t, limit, potential);
        }
        auto initial = bounded_mcmf(vector<long long>(edges.size()), cost).value();
        Residual r(n);
        for (int i = 0; i < (int)edges.size(); ++i) {
            auto e = edges[i];
            int id = r.add(e.u, e.v, e.w, cost[i]);
            r.push(id, initial.flow[i]);
        }
        vector<FlowCost> h(n);
        for (int k = 1; k < n; ++k) {
            bool changed = false;
            for (int u = 0; u < n; ++u)
                for (int id : r.out[u]) {
                    auto e = r.a[id];
                    if (e.cap && h[e.to] > h[u] + e.cost) h[e.to] = h[u] + e.cost, changed = true;
                }
            if (!changed) break;
        }
        return r.slope(s, t, limit, h, initial.cost);
    }

    pair<long long, FlowCost> min_cost_max_flow(int s, int t, const vector<long long>& cost,
                                                long long limit = LLONG_MAX) const {
        return min_cost_slope(s, t, cost, limit).back();
    }

    // Gomory-Hu：树上路径最小边权等于两点最小割。n-1 次最大流。
    Graph<false> gomory_hu_tree() const {
        static_assert(!Directed, "undirected graph required");
        Graph<false> tree(n);
        vector<int> parent(n);
        vector<long long> value(n);
        for (int u = 1; u < n; ++u) {
            int p = parent[u];
            auto [f, side] = min_cut(u, p);
            for (int v = u + 1; v < n; ++v)
                if (parent[v] == p && side[v]) parent[v] = u;
            if (side[parent[p]]) {
                parent[u] = parent[p];
                parent[p] = u;
                value[u] = value[p];
                value[p] = f;
            } else
                value[u] = f;
        }
        for (int u = 1; u < n; ++u)
            tree.add_edge(u, parent[u], value[u]);
        return tree;
    }

    // Stoer-Wagner 全局最小割，返回 {割值, 一侧标记}。O(n^3) 时间、O(n^2) 空间。
    pair<long long, vector<char>> global_min_cut() const {
        static_assert(!Directed, "undirected graph required");
        vector<char> side(n);
        if (n < 2) return {0, side};
        vector<vector<long long>> w(n, vector<long long>(n));
        vector<int> active(n);
        iota(active.begin(), active.end(), 0);
        vector<vector<int>> group(n);
        for (int u : active)
            group[u] = {u};
        for (auto e : edges) {
            assert(e.w >= 0);
            if (e.u != e.v) w[e.u][e.v] += e.w, w[e.v][e.u] += e.w;
        }
        long long best = LLONG_MAX;
        while (active.size() >= 2) {
            vector<long long> weight(n);
            vector<char> used(n);
            int prev = -1;
            for (size_t step = 0; step < active.size(); ++step) {
                int u = active.front();
                for (int v : active)
                    if (!used[v] && (used[u] || weight[v] > weight[u])) u = v;
                if (step + 1 == active.size()) {
                    if (active.size() == (size_t)n || weight[u] < best) {
                        best = weight[u];
                        fill(side.begin(), side.end(), false);
                        for (int v : group[u])
                            side[v] = true;
                    }
                    for (int v : active)
                        if (v != prev && v != u) w[prev][v] = w[v][prev] = w[prev][v] + w[u][v];
                    group[prev].insert(group[prev].end(), group[u].begin(), group[u].end());
                    active.erase(find(active.begin(), active.end(), u));
                    break;
                }
                used[u] = true;
                prev = u;
                for (int v : active)
                    if (!used[v]) weight[v] += w[u][v];
            }
        }
        return {best, side};
    }

    // ---------------- 匹配、覆盖与团 ----------------
    // 匹配返回 mate，未匹配点为 -1。二分图接口在输入含奇环时抛出 invalid_argument。
    // color 由每个连通块的任意一个点开始二染色。
    vector<int> matching_colors() const {
        static_assert(!Directed, "matching requires an undirected graph");
        auto color = get_bipartite_color();
        if (n && color.empty()) throw invalid_argument("graph is not bipartite");
        return color;
    }

    // Hopcroft-Karp，O((n+m)sqrt(n))。只把左部点压入显式栈。
    vector<int> bipartite_matching() const { return match_by_color(matching_colors()); }

private:
    // BFS 只给左部点分层。栈内相邻两点由一条非匹配边和一条匹配边相连。
    // 沿最短增广路回退时，旧匹配点就是上一层要接入的右部点。
    vector<int> match_by_color(const vector<int>& color) const {
        vector<int> mate(n, -1), level(n), cur(n), q, path;
        for (int u = 0; u < n; ++u)
            if (!color[u]) {
                for (auto e : adj[u])
                    if (mate[e.to] < 0) {
                        mate[u] = e.to;
                        mate[e.to] = u;
                        break;
                    }
            }
        for (;;) {
            fill(level.begin(), level.end(), -1);
            fill(cur.begin(), cur.end(), 0);
            q.clear();
            for (int u = 0; u < n; ++u)
                if (!color[u] && mate[u] < 0) {
                    level[u] = 0;
                    q.push_back(u);
                }
            int shortest = INT_MAX;
            for (size_t i = 0; i < q.size(); ++i) {
                int u = q[i];
                if (level[u] >= shortest) break;
                for (auto e : adj[u]) {
                    int w = mate[e.to];
                    if (w < 0)
                        shortest = level[u] + 1;
                    else if (level[w] < 0) {
                        level[w] = level[u] + 1;
                        q.push_back(w);
                    }
                }
            }
            if (shortest == INT_MAX) return mate;
            for (int root : q)
                if (!level[root] && mate[root] < 0) {
                    path.push_back(root);
                    while (!path.empty()) {
                        int u = path.back();
                        if (cur[u] == (int)adj[u].size()) {
                            level[u] = -1;
                            path.pop_back();
                            continue;
                        }
                        int v = adj[u][cur[u]++].to, w = mate[v];
                        if (w >= 0) {
                            if (level[w] == level[u] + 1 && level[w] < shortest) path.push_back(w);
                        } else if (level[u] + 1 == shortest) {
                            while (!path.empty()) {
                                int x = path.back();
                                path.pop_back();
                                int old = mate[x];
                                mate[x] = v;
                                mate[v] = x;
                                level[x] = -1;
                                v = old;
                            }
                        }
                    }
                }
        }
    }

public:
    // 最小点覆盖与最大独立集均返回点编号列表。
    vector<int> bipartite_min_vertex_cover() const {
        auto color = matching_colors(), mate = match_by_color(color);
        vector<int> q, cover;
        vector<char> seen(n);
        for (int u = 0; u < n; ++u)
            if (!color[u] && mate[u] < 0) seen[u] = true, q.push_back(u);
        for (size_t i = 0; i < q.size(); ++i) {
            int u = q[i];
            for (auto a : adj[u]) {
                int v = a.to;
                if ((mate[u] == v) != bool(color[u]) || seen[v]) continue;
                seen[v] = true;
                q.push_back(v);
            }
        }
        for (int u = 0; u < n; ++u)
            if (bool(color[u]) == bool(seen[u])) cover.push_back(u);
        return cover;
    }

    vector<int> bipartite_max_independent_set() const {
        vector<char> used(n);
        vector<int> ans;
        for (int u : bipartite_min_vertex_cover())
            used[u] = true;
        for (int u = 0; u < n; ++u)
            if (!used[u]) ans.push_back(u);
        return ans;
    }

    // KM / Hungarian；缺边和负权均可，无完美匹配返回 nullopt。O(n^3)。
    optional<pair<FlowCost, vector<int>>> km_matching() const {
        auto color = matching_colors();
        vector<int> left, right;
        for (int u = 0; u < n; ++u)
            (color[u] ? right : left).push_back(u);
        if (left.size() != right.size()) return nullopt;
        const FlowCost big = FlowCost(1) << 120;
        int k = (int)left.size();
        vector<int> pos(n);
        for (int i = 1; i <= k; ++i)
            pos[right[i - 1]] = i;
        vector<vector<FlowCost>> a(k + 1, vector<FlowCost>(k + 1, big));
        for (int i = 1; i <= k; ++i)
            for (auto e : adj[left[i - 1]])
                a[i][pos[e.to]] = min(a[i][pos[e.to]], -FlowCost(e.w));
        vector<FlowCost> u(k + 1), v(k + 1);
        vector<int> p(k + 1), way(k + 1);
        for (int i = 1; i <= k; ++i) {
            vector<FlowCost> slack(k + 1, big);
            vector<char> used(k + 1);
            int col = 0;
            p[0] = i;
            do {
                int row = p[col], next = -1;
                FlowCost delta = big;
                used[col] = true;
                for (int j = 1; j <= k; ++j)
                    if (!used[j]) {
                        if (a[row][j] != big) {
                            FlowCost reduced = a[row][j] - u[row] - v[j];
                            if (reduced < slack[j]) slack[j] = reduced, way[j] = col;
                        }
                        if (slack[j] < delta) delta = slack[j], next = j;
                    }
                if (next == -1) return nullopt;
                for (int j = 0; j <= k; ++j) {
                    if (used[j])
                        u[p[j]] += delta, v[j] -= delta;
                    else if (slack[j] != big)
                        slack[j] -= delta;
                }
                col = next;
            } while (p[col]);
            do {
                int last = way[col];
                p[col] = p[last];
                col = last;
            } while (col);
        }
        vector<int> mate(n, -1);
        FlowCost weight = 0;
        for (int j = 1; j <= k; ++j) {
            int x = left[p[j] - 1], y = right[j - 1];
            mate[x] = y;
            mate[y] = x;
            weight -= a[p[j]][j];
        }
        return pair<FlowCost, vector<int>>{weight, mate};
    }

    // Edmonds 带花树，同库 graph/matching/general.cpp 的缩花与增广。O(nm+n^3)。
    vector<int> general_matching() const {
        static_assert(!Directed, "matching requires an undirected graph");
        vector<int> mate(n, -1), pre(n), base(n);
        for (int root = 0; root < n; ++root)
            if (mate[root] == -1) {
                iota(base.begin(), base.end(), 0);
                fill(pre.begin(), pre.end(), -1);
                vector<char> seen(n);
                vector<int> q{root};
                seen[root] = true;
                bool found = false;
                for (size_t i = 0; i < q.size() && !found; ++i) {
                    int u = q[i];
                    for (auto a : adj[u]) {
                        int v = a.to;
                        if (base[u] == base[v] || mate[u] == v) continue;
                        if (v == root || (mate[v] >= 0 && pre[mate[v]] >= 0)) {
                            vector<char> ancestor(n), blossom(n);
                            int p = base[u];
                            for (;;) {
                                ancestor[p] = true;
                                if (mate[p] < 0) break;
                                p = base[pre[mate[p]]];
                            }
                            p = base[v];
                            while (!ancestor[p])
                                p = base[pre[mate[p]]];
                            auto mark = [&](int x, int via) {
                                while (base[x] != p) {
                                    blossom[base[x]] = blossom[base[mate[x]]] = true;
                                    pre[x] = via;
                                    via = mate[x];
                                    x = pre[via];
                                }
                            };
                            mark(u, v);
                            mark(v, u);
                            for (int x = 0; x < n; ++x)
                                if (blossom[base[x]]) {
                                    base[x] = p;
                                    if (!seen[x]) seen[x] = true, q.push_back(x);
                                }
                        } else if (pre[v] < 0) {
                            pre[v] = u;
                            if (mate[v] < 0) {
                                while (v >= 0) {
                                    int x = pre[v], next = mate[x];
                                    mate[x] = v;
                                    mate[v] = x;
                                    v = next;
                                }
                                found = true;
                                break;
                            }
                            if (!seen[mate[v]]) seen[mate[v]] = true, q.push_back(mate[v]);
                        }
                    }
                }
            }
        return mate;
    }

    // 按贪心着色上界剪枝求最大团，最坏指数时间。忽略自环并合并重边。
    vector<int> max_clique() const {
        static_assert(!Directed, "clique requires an undirected graph");
        vector<vector<char>> linked(n, vector<char>(n));
        for (auto e : edges)
            if (e.u != e.v) linked[e.u][e.v] = linked[e.v][e.u] = true;
        vector<int> best, path, candidates(n);
        iota(candidates.begin(), candidates.end(), 0);
        auto search = [&](auto&& self, vector<int> c) -> void {
            vector<int> order, bound;
            for (int color = 1; !c.empty(); ++color) {
                vector<int> group, rest;
                for (int u : c) {
                    if (any_of(group.begin(), group.end(), [&](int v) { return linked[u][v]; }))
                        rest.push_back(u);
                    else
                        group.push_back(u), order.push_back(u), bound.push_back(color);
                }
                c.swap(rest);
            }
            for (int i = (int)order.size() - 1; i >= 0; --i) {
                if ((int)path.size() + bound[i] <= (int)best.size()) return;
                int u = order[i];
                path.push_back(u);
                if (path.size() > best.size()) best = path;
                vector<int> next;
                for (int j = 0; j < i; ++j)
                    if (linked[u][order[j]]) next.push_back(order[j]);
                if (!next.empty()) self(self, std::move(next));
                path.pop_back();
            }
        };
        search(search, std::move(candidates));
        return best;
    }

    vector<int> max_independent_set() const { return complement().max_clique(); }

    // 带权 Edmonds 带花树：求总权最大匹配，可留空点。内部用 1..n 及花编号。
    // 重边只取较大者，自环和非正权边均可忽略。O(n^3) 时间，O(n^2) 空间。
    struct WeightedBlossom {
        struct Link {
            int u = 0, v = 0;
            long long w = 0;
        };

        int n, used, size;
        vector<vector<Link>> g;
        vector<vector<int>> flower, from;
        vector<FlowCost> label;
        // base 是当前最外层的花。state=-1/0/1 分别代表未访问、外点、内点。
        // slack[x] 是从外点连向 x 且对偶松弛量最小的边的起点。
        vector<int> mate, slack, base, parent, state, seen;
        int stamp = 0;
        queue<int> q;

        explicit WeightedBlossom(int n)
            : n(n), used(n), size(2 * n + 1), g(size, vector<Link>(size)), flower(size),
              from(size, vector<int>(n + 1)), label(size), mate(size), slack(size), base(size), parent(size),
              state(size), seen(size) {
            for (int u = 1; u <= n; ++u)
                base[u] = from[u][u] = u;
        }

        void add(int u, int v, long long w) {
            if (u != v && w > g[u][v].w) g[u][v] = {u, v, w}, g[v][u] = {v, u, w};
        }

        FlowCost gap(Link e) const { return label[e.u] + label[e.v] - 2 * FlowCost(e.w); }

        void improve(int u, int x) {
            if (!slack[x] || gap(g[u][x]) < gap(g[slack[x]][x])) slack[x] = u;
        }

        void reset_slack(int x) {
            slack[x] = 0;
            for (int u = 1; u <= n; ++u)
                if (g[u][x].w && base[u] != x && state[base[u]] == 0) improve(u, x);
        }

        void enqueue(int x) {
            if (x <= n)
                q.push(x);
            else
                for (int y : flower[x])
                    enqueue(y);
        }

        void set_base(int x, int b) {
            base[x] = b;
            if (x > n)
                for (int y : flower[x])
                    set_base(y, b);
        }

        // 调整花的方向，使偶数段 0..p 构成交错路。
        int orient(int b, int x) {
            auto& f = flower[b];
            int p = int(find(f.begin(), f.end(), x) - f.begin());
            if (p & 1) {
                std::reverse(f.begin() + 1, f.end());
                p = (int)f.size() - p;
            }
            return p;
        }

        void link(int u, int v) {
            Link e = g[u][v];
            mate[u] = e.v;
            if (u <= n) return;
            int x = from[u][e.u], p = orient(u, x);
            for (int i = 0; i < p; ++i)
                link(flower[u][i], flower[u][i ^ 1]);
            link(x, v);
            rotate(flower[u].begin(), flower[u].begin() + p, flower[u].end());
        }

        void augment(int u, int v) {
            while (u) {
                int x = base[mate[u]];
                link(u, v);
                if (!x) break;
                v = x;
                u = base[parent[x]];
                link(x, u);
            }
        }

        int common(int u, int v) {
            ++stamp;
            while (u || v) {
                if (u) {
                    if (seen[u] == stamp) return u;
                    seen[u] = stamp;
                    u = base[mate[u]];
                    if (u) u = base[parent[u]];
                }
                swap(u, v);
            }
            return 0;
        }

        // 两个同树外点相连，沿交错路回溯到公共祖先 p。将所得奇环收缩为新外点。
        void contract(int u, int p, int v) {
            int b = n + 1;
            while (b <= used && base[b])
                ++b;
            used = max(used, b);
            label[b] = 0;
            state[b] = 0;
            mate[b] = mate[p];
            auto& f = flower[b];
            f = {p};
            auto collect = [&](int x) {
                while (x != p) {
                    f.push_back(x);
                    int y = base[mate[x]];
                    f.push_back(y);
                    enqueue(y);
                    x = base[parent[y]];
                }
            };
            collect(u);
            std::reverse(f.begin() + 1, f.end());
            collect(v);
            set_base(b, b);
            for (int x = 1; x <= used; ++x)
                g[b][x] = g[x][b] = {};
            fill(from[b].begin(), from[b].end(), 0);
            for (int y : f) {
                for (int x = 1; x <= used; ++x)
                    if (g[y][x].w && (!g[b][x].w || gap(g[y][x]) < gap(g[b][x]))) {
                        g[b][x] = g[y][x];
                        g[x][b] = g[x][y];
                    }
                for (int x = 1; x <= n; ++x)
                    if (from[y][x]) from[b][x] = y;
            }
            reset_slack(b);
        }

        // 内花的对偶变量降至零，恢复入边到花基之间的交错路。
        void expand(int b) {
            auto& f = flower[b];
            for (int x : f)
                set_base(x, x);
            int x = from[b][g[b][parent[b]].u], p = orient(b, x);
            for (int i = 0; i < p; i += 2) {
                int a = f[i], c = f[i + 1];
                parent[a] = g[c][a].u;
                state[a] = 1;
                state[c] = 0;
                slack[a] = 0;
                reset_slack(c);
                enqueue(c);
            }
            state[x] = 1;
            parent[x] = parent[b];
            for (int i = p + 1; i < (int)f.size(); ++i)
                state[f[i]] = -1, reset_slack(f[i]);
            base[b] = 0;
        }

        bool tight(Link e) {
            int u = base[e.u], v = base[e.v];
            if (state[v] == -1) {
                parent[v] = e.u;
                state[v] = 1;
                int x = base[mate[v]];
                slack[v] = slack[x] = 0;
                state[x] = 0;
                enqueue(x);
            } else if (state[v] == 0) {
                int p = common(u, v);
                if (!p) {
                    augment(u, v);
                    augment(v, u);
                    return true;
                }
                contract(u, p, v);
            }
            return false;
        }

        // 一个阶段只增广一次。没有新的紧边时，同步调整所有外点、内点与花的对偶变量。
        bool phase() {
            fill(state.begin(), state.end(), -1);
            fill(slack.begin(), slack.end(), 0);
            q = {};
            for (int x = 1; x <= used; ++x)
                if (base[x] == x && !mate[x]) parent[x] = 0, state[x] = 0, enqueue(x);
            if (q.empty()) return false;
            for (;;) {
                while (!q.empty()) {
                    int u = q.front();
                    q.pop();
                    if (state[base[u]] == 1) continue;
                    for (int v = 1; v <= n; ++v)
                        if (g[u][v].w && base[u] != base[v]) {
                            if (!gap(g[u][v])) {
                                if (tight(g[u][v])) return true;
                            } else
                                improve(u, base[v]);
                        }
                }
                FlowCost d = FlowCost(1) << 120;
                for (int b = n + 1; b <= used; ++b)
                    if (base[b] == b && state[b] == 1) d = min(d, label[b] / 2);
                for (int x = 1; x <= used; ++x)
                    if (base[x] == x && slack[x]) {
                        FlowCost z = gap(g[slack[x]][x]);
                        if (state[x] == -1) d = min(d, z);
                        if (state[x] == 0) d = min(d, z / 2);
                    }
                for (int u = 1; u <= n; ++u) {
                    if (state[base[u]] == 0) {
                        if (label[u] <= d) return false;
                        label[u] -= d;
                    } else if (state[base[u]] == 1)
                        label[u] += d;
                }
                for (int b = n + 1; b <= used; ++b)
                    if (base[b] == b) {
                        if (state[b] == 0) label[b] += 2 * d;
                        if (state[b] == 1) label[b] -= 2 * d;
                    }
                for (int x = 1; x <= used; ++x)
                    if (base[x] == x && slack[x] && base[slack[x]] != x && !gap(g[slack[x]][x]) &&
                        tight(g[slack[x]][x]))
                        return true;
                for (int b = n + 1; b <= used; ++b)
                    if (base[b] == b && state[b] == 1 && !label[b]) expand(b);
            }
        }

        pair<FlowCost, vector<int>> solve() {
            long long mx = 0;
            for (int u = 1; u <= n; ++u)
                for (int v = 1; v <= n; ++v)
                    mx = max(mx, g[u][v].w);
            fill(label.begin() + 1, label.begin() + n + 1, mx);
            while (phase()) {}
            FlowCost total = 0;
            vector<int> ans(n, -1);
            for (int u = 1; u <= n; ++u)
                if (mate[u]) {
                    ans[u - 1] = mate[u] - 1;
                    if (mate[u] < u) total += g[u][mate[u]].w;
                }
            return {total, ans};
        }
    };

    pair<FlowCost, vector<int>> general_weighted_matching() const {
        static_assert(!Directed, "matching requires an undirected graph");
        WeightedBlossom b(n);
        for (auto e : edges)
            b.add(e.u + 1, e.v + 1, e.w);
        return b.solve();
    }

private:
    // ---------------- 最小树形图与 Steiner 树 ----------------
    // graph/directed-mst.cpp
    struct Directed_MST {
        struct edge {
            int u, v;
            ll w;
        };

        struct result {
            bool ok = false;
            __int128 cost = 0;
            vector<int> id;
        };

        int n = 0;
        vector<edge> e = vector<edge>(1);

        void set() {
            n = 0;
            e.assign(1, {});
        }

        void setN(int _n) {
            assert(0 <= _n && _n < INT_MAX);
            set();
            n = _n;
        }

        // Vertices / edge ids are 1-based. Negative weights, loops and parallel
        // edges are allowed; edges point away from the chosen root.
        int add_edge(int u, int v, ll w) {
            assert(1 <= min(u, v) && max(u, v) <= n && e.size() < INT_MAX);
            int id = e.size();
            e.push_back({u, v, w});
            return id;
        }

    private:
        struct heap {
            struct node {
                int ls = 0, rs = 0, dis = 0, id = 0;
                __int128 w = 0, lazy = 0;
            };

            vector<node> a = vector<node>(1);

            void add(int u, __int128 w) {
                if (u) a[u].w += w, a[u].lazy += w;
            }

            void down(int u) {
                if (!a[u].lazy) return;
                add(a[u].ls, a[u].lazy);
                add(a[u].rs, a[u].lazy);
                a[u].lazy = 0;
            }

            int merge(int u, int v) {
                if (!u || !v) return u | v;
                if (a[u].w > a[v].w || (a[u].w == a[v].w && a[u].id > a[v].id)) swap(u, v);
                down(u);
                a[u].rs = merge(a[u].rs, v);
                if (a[a[u].ls].dis < a[a[u].rs].dis) swap(a[u].ls, a[u].rs);
                a[u].dis = a[a[u].rs].dis + 1;
                return u;
            }

            int push(int u, int id, ll w) {
                a.push_back({0, 0, 1, id, w, 0});
                return merge(u, (int)a.size() - 1);
            }

            int pop(int u) {
                down(u);
                return merge(a[u].ls, a[u].rs);
            }
        };

        struct DSU {
            vector<int> fa, siz;
            vector<pair<int, int>> stk;

            DSU(int n) : fa(n + 1), siz(n + 1, 1) { iota(fa.begin(), fa.end(), 0); }

            int find(int u) const {
                while (fa[u] != u)
                    u = fa[u];
                return u;
            }

            bool join(int u, int v) {
                u = find(u);
                v = find(v);
                if (u == v) return false;
                if (siz[u] < siz[v]) swap(u, v);
                stk.emplace_back(u, v);
                fa[v] = u;
                siz[u] += siz[v];
                return true;
            }

            void rollback(int t) {
                while ((int)stk.size() > t) {
                    auto [u, v] = stk.back();
                    stk.pop_back();
                    fa[v] = v;
                    siz[u] -= siz[v];
                }
            }
        };

    public:
        // Root S; return ok=false if impossible. Otherwise cost is __int128,
        // id[v] is the incoming edge id and id[S]=0. O((n+m)*log(n+1)).
        result solve(int S) const {
            assert(1 <= S && S <= n);
            DSU dsu(n);
            dsu.stk.reserve(n);
            heap h;
            vector<int> rt(n + 1), seen(n + 1), path(n), q(n), in(n + 1);
            // Keep one cheapest edge per ordered pair, also bounding heap size by n*n.
            {
                vector<int> pos(n + 2), ids(e.size()), vis(n + 1), best(n + 1), a;
                for (int id = 1; id < (int)e.size(); ++id)
                    if (e[id].u != e[id].v && e[id].v != S) ++pos[e[id].v + 1];
                partial_sum(pos.begin(), pos.end(), pos.begin());
                auto cur = pos;
                for (int id = 1; id < (int)e.size(); ++id)
                    if (e[id].u != e[id].v && e[id].v != S) ids[cur[e[id].v]++] = id;
                for (int v = 1; v <= n; v++) {
                    a.clear();
                    for (int i = pos[v]; i < pos[v + 1]; ++i) {
                        int id = ids[i];
                        int u = e[id].u;
                        if (vis[u] != v)
                            vis[u] = v, best[u] = id, a.push_back(u);
                        else if (e[id].w < e[best[u]].w)
                            best[u] = id;
                    }
                    if (v != S && a.empty()) return {};
                    for (int u : a)
                        rt[v] = h.push(rt[v], best[u], e[best[u]].w);
                }
            }

            struct cycle {
                int u, t;
                vector<int> e;
            };

            vector<cycle> cyc;
            __int128 cost = 0;
            seen[S] = -1;
            for (int s = 1; s <= n; s++) {
                int u = dsu.find(s), top = 0;
                while (!seen[u]) {
                    while (rt[u] && dsu.find(e[h.a[rt[u]].id].u) == u)
                        rt[u] = h.pop(rt[u]);
                    if (!rt[u]) return {};
                    int id = h.a[rt[u]].id;
                    __int128 w = h.a[rt[u]].w;
                    cost += w;
                    h.add(rt[u], -w);
                    rt[u] = h.pop(rt[u]);
                    q[top] = id;
                    path[top++] = u;
                    seen[u] = s;
                    u = dsu.find(e[id].u);
                    if (seen[u] == s) {
                        int end = top, t = dsu.stk.size(), r = 0, v;
                        do {
                            v = path[--top];
                            r = h.merge(r, rt[v]);
                        } while (dsu.join(u, v));
                        u = dsu.find(u);
                        rt[u] = r;
                        seen[u] = 0;
                        cyc.push_back({u, t, vector<int>(q.begin() + top, q.begin() + end)});
                    }
                }
                for (int i = 0; i < top; i++)
                    in[dsu.find(e[q[i]].v)] = q[i];
            }
            for (int i = (int)cyc.size() - 1; i >= 0; i--) {
                auto& c = cyc[i];
                int id = in[c.u];
                assert(id);
                dsu.rollback(c.t);
                for (int x : c.e)
                    in[dsu.find(e[x].v)] = x;
                in[dsu.find(e[id].v)] = id;
            }
            return {true, cost, move(in)};
        }
    };

    // graph/steiner-tree.cpp
    struct Steiner_Tree {
    private:
        static constexpr ll inf = LLONG_MAX;
        int n = 0;
        vector<vector<pair<int, ll>>> edg;

    public:
        void set() {
            n = 0;
            edg.clear();
        }

        void setN(int _n) {
            assert(0 <= _n && _n < INT_MAX);
            n = _n;
            edg.assign(n + 1, {});
        }

        // Undirected, vertices 1..n; weights must be nonnegative and < LLONG_MAX.
        void add_edge(int u, int v, ll w) {
            assert(1 <= min(u, v) && max(u, v) <= n && 0 <= w && w < inf);
            edg[u].push_back({v, w});
            edg[v].push_back({u, w});
        }

        // Minimum cost, -1 if disconnected; repeated terminals ignored.
        // Empty / single-terminal set returns 0; finite answers < LLONG_MAX.
        // For k terminals: O(n*3^k+m*log(m+2)*2^k) time, O(n*2^k+n+m) space.
        ll solve(vector<int> s) const {
            for (int u : s)
                assert(1 <= u && u <= n);
            sort(s.begin(), s.end());
            s.erase(unique(s.begin(), s.end()), s.end());
            if (s.size() <= 1) return 0;
            // Fix one terminal as the root, saving half of the subset states.
            int rt = s.back();
            s.pop_back();
            assert(s.size() < 31);
            int k = s.size(), N = 1 << k;
            size_t len = (size_t)n + 1;
            vector<ll> f;
            assert((size_t)N <= f.max_size() / len);
            f.assign((size_t)N * len, inf);
            for (int i = 0; i < k; i++)
                f[(size_t)(1 << i) * len + s[i]] = 0;
            vector<pair<ll, int>> q;
            q.reserve(n);
            greater<pair<ll, int>> cmp;
            for (int mask = 1; mask < N; mask++) {
                ll* d = f.data() + (size_t)mask * len;
                int rest = mask & (mask - 1);
                for (int sub = rest; sub; sub = (sub - 1) & rest) {
                    int other = mask ^ sub;
                    const ll *a = f.data() + (size_t)sub * len, *b = f.data() + (size_t)other * len;
                    for (int u = 1; u <= n; u++)
                        if (a[u] < d[u] && b[u] < d[u] - a[u]) d[u] = a[u] + b[u];
                }
                q.clear();
                for (int u = 1; u <= n; u++)
                    if (d[u] != inf) q.push_back({d[u], u});
                if (q.empty()) return -1; // A disconnected terminal subset rules out every solution.
                make_heap(q.begin(), q.end(), cmp);
                while (!q.empty()) {
                    auto [dd, u] = q.front();
                    pop_heap(q.begin(), q.end(), cmp);
                    q.pop_back();
                    if (dd != d[u]) continue;
                    if (mask == N - 1 && u == rt) return dd;
                    for (auto [v, w] : edg[u])
                        if (w < d[v] - dd) {
                            d[v] = dd + w;
                            q.push_back({d[v], v});
                            push_heap(q.begin(), q.end(), cmp);
                        }
                }
            }
            return -1;
        }
    };

public:
    // 最小外向树形图。复用 graph/directed-mst.cpp；返回原图的入边 id，根为 -1。
    struct Arborescence {
        __int128 cost;
        vector<int> incoming;
    };

    optional<Arborescence> directed_mst(int root) const {
        static_assert(Directed, "an arborescence needs directed edges");
        Directed_MST solver;
        solver.setN(n);
        solver.e.reserve(edges.size() + 1);
        for (auto e : edges)
            solver.add_edge(e.u + 1, e.v + 1, e.w);
        auto res = solver.solve(root + 1);
        if (!res.ok) return nullopt;
        vector<int> id(n);
        for (int v = 0; v < n; ++v)
            id[v] = res.id[v + 1] - 1;
        return Arborescence{res.cost, move(id)};
    }

    // 非负无向图，小终端集的最小连接代价，无解为 -1。复用 graph/steiner-tree.cpp。
    Weight steiner_tree(vector<int> terminals) const {
        static_assert(!Directed, "Steiner DP needs an undirected graph");
        Steiner_Tree solver;
        solver.setN(n);
        for (auto e : edges)
            solver.add_edge(e.u + 1, e.v + 1, e.w);
        for (int& v : terminals)
            ++v;
        return solver.solve(move(terminals));
    }
};

// !!!!! 两份基本模板可以同时粘贴。带权距离及费用的取值限制见对应接口。 !!!!
