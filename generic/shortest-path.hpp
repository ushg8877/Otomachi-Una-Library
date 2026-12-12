#pragma once

namespace cp {

// adj[u] 可遍历，边 e 至少有 int to。可直接传图模板的 g.adj，点号从 0 开始。
// Dist::zero() 是起点，Dist::inf() 严格大于全部有限标号。仅用 < 比较。
// extend(d,e) 须保序，等价的标号经同一条边后仍等价。默认调用 d.extend(e)。
// 以上条件保证每点只保留一个最佳标号即可。多个不可比的 Pareto 状态须拆点。
template <class W>
struct PathEdge {
    int to;
    W w;
};

// 常规加权距离。max() 留给不可达，所有参与松弛的有限路径权和须能用 T 表示。
template <class T>
struct AdditiveDist {
    T value;

    static AdditiveDist zero() { return {T(0)}; }

    static AdditiveDist inf() { return {std::numeric_limits<T>::max()}; }

    bool operator<(const AdditiveDist& o) const { return value < o.value; }

    template <class Edge>
    AdditiveDist extend(const Edge& e) const {
        return {T(value + e.w)};
    }
};

struct ExtendDistance {
    template <class D, class E>
    auto operator()(const D& d, const E& e) const {
        return d.extend(e);
    }
};

template <class Dist>
struct PathLabels {
    std::vector<Dist> dist;
    std::vector<int> parent;
    int source;

    PathLabels(int n, int s) : dist(n, Dist::inf()), parent(n, -1), source(s) {
        assert(0 <= s && s < n);
        dist[s] = Dist::zero();
    }

    // 一条最优路径（含起终点）。不可达返回空序列。
    std::vector<int> path_to(int t) const {
        assert(0 <= t && t < (int)dist.size());
        if (!(dist[t] < Dist::inf())) return {};
        std::vector<int> path;
        for (int v = t;; v = parent[v]) {
            path.push_back(v);
            if (v == source) break;
        }
        std::reverse(path.begin(), path.end());
        return path;
    }
};

// Dijkstra 要求 extend(d,e) 不优于 d。O((n+m)log(m+2))，只保存严格改善产生的前驱。
// 示例（下方函数也可沿用 g 和 D）：
// using D=cp::AdditiveDist<long long>;
// std::vector<std::vector<cp::PathEdge<int>>> g{{{1,0},{2,1}},{{2,1}},{}};
// auto d=cp::dijkstra<D>(g,0); // d.dist[2].value == 1
template <class Dist, class Adj, class Extend = ExtendDistance>
PathLabels<Dist> dijkstra(const Adj& adj, int s, Extend extend = {}) {
    int n = (int)adj.size();
    PathLabels<Dist> result(n, s);

    struct Item {
        Dist d;
        int u;
    };

    auto greater_dist = [](const Item& a, const Item& b) {
        return b.d < a.d;
    };
    std::priority_queue<Item, std::vector<Item>, decltype(greater_dist)> heap(greater_dist);
    heap.push({result.dist[s], s});
    while (!heap.empty()) {
        auto cur = heap.top();
        heap.pop();
        if (result.dist[cur.u] < cur.d) continue;
        for (const auto& e : adj[cur.u]) {
            int v = e.to;
            Dist cand = extend(cur.d, e);
            if (cand < result.dist[v]) {
                result.dist[v] = cand;
                result.parent[v] = cur.u;
                heap.push({std::move(cand), v});
            }
        }
    }
    return result;
}

// 0-1 BFS 按层从 deque 两端扩展，O(n+m)。cost01(e) 须返回 0 或 1。
// Dist 的次序须等同于累计 1 边数的次序（同层等价）。有次级优化目标时用 dijkstra。
// 例：auto d=cp::zero_one_bfs<D>(g,0,[](auto e){return e.w;}); // d.dist[2].value == 1
template <class Dist, class Adj, class Cost01, class Extend = ExtendDistance>
PathLabels<Dist> zero_one_bfs(const Adj& adj, int s, Cost01 cost01, Extend extend = {}) {
    int n = (int)adj.size();
    PathLabels<Dist> result(n, s);
    std::deque<int> q{s};
    std::vector<char> done(n);
    while (!q.empty()) {
        int u = q.front();
        q.pop_front();
        if (done[u]) continue;
        done[u] = true;
        for (const auto& e : adj[u]) {
            int v = e.to, cost = cost01(e);
            assert(cost == 0 || cost == 1);
            Dist cand = extend(result.dist[u], e);
            if (cand < result.dist[v]) {
                result.dist[v] = std::move(cand);
                result.parent[v] = u;
                if (cost)
                    q.push_back(v);
                else
                    q.push_front(v);
            }
        }
    }
    return result;
}

// SPFA 可处理负权。只检查起点可达部分。候选严格改善且见证游走达到 n 条边时返回 nullopt。
// 在普通加法距离下这等价于存在可达负环。对自定义 Dist，此信号表示出现严格改善的环；
// 使用者应保证这种环使问题无有限最优解（需要有限次绕环的模型应先将次数计入状态）。
// 例：auto d=cp::spfa<D>(g,0); if(d) { auto p=d->path_to(2); }
template <class Dist, class Adj, class Extend = ExtendDistance>
std::optional<PathLabels<Dist>> spfa(const Adj& adj, int s, Extend extend = {}) {
    int n = (int)adj.size();
    PathLabels<Dist> result(n, s);
    std::vector<int> length(n);
    std::vector<char> queued(n);
    std::queue<int> q;
    q.push(s);
    queued[s] = true;
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        queued[u] = false;
        for (const auto& e : adj[u]) {
            int v = e.to;
            Dist cand = extend(result.dist[u], e);
            if (cand < result.dist[v]) {
                if (length[u] + 1 >= n) return std::nullopt;
                length[v] = length[u] + 1;
                result.dist[v] = std::move(cand);
                result.parent[v] = u;
                if (!queued[v]) {
                    queued[v] = true;
                    q.push(v);
                }
            }
        }
    }
    return result;
}

template <class Count>
struct WalkCounts {
    std::vector<Count> ways;    // 不可达为 0；infinite[v] 为真时忽略本项
    std::vector<char> infinite; // 可经过最优边环再走到 v，有无穷多条最优游走
};

// 在已经求出的最优标号上计数。每条紧边都能从最优前缀转移到最优后缀端点标号。
// 按不同边序列计数，重边分别计，包含 s 到自身的空路。紧边环及其后继标为 infinite。
// 当每条边的 extend 严格保序（如加法、字典序加法）时，所有最优游走都只用紧边。
// 对 max 型瓶颈距离，非最优前缀也可能得到最优终值，此函数只统计前缀均最优的游走。
// Count(0)、Count(1)、a+b 必须可用；方案数较大时可用 ModInt。额外 O(n+m) 时间、O(n) 空间，extend 须可重复调用。
// 例：auto w=cp::count_optimal_walks<int>(g,d); // 在上例中 w.ways[2]==2
template <class Count, class Adj, class Dist, class Extend = ExtendDistance>
WalkCounts<Count> count_optimal_walks(const Adj& adj, const PathLabels<Dist>& d, Extend extend = {}) {
    int n = (int)adj.size();
    assert(n == (int)d.dist.size());
    const Dist infinity = Dist::inf();
    // 两趟扫描共享一个判定。避免再复制整张紧边图，重边仍逐条计数。
    std::vector<int> indegree(n), q;
    q.reserve(n);
    auto for_tight = [&](int u, auto visit) {
        if (!(d.dist[u] < infinity)) return;
        for (const auto& e : adj[u]) {
            int v = e.to;
            if (!(d.dist[v] < infinity)) continue;
            Dist cand = extend(d.dist[u], e);
            if (!(cand < d.dist[v]) && !(d.dist[v] < cand)) visit(v);
        }
    };
    for (int u = 0; u < n; ++u)
        for_tight(u, [&](int v) { ++indegree[v]; });
    WalkCounts<Count> res{std::vector<Count>(n, Count(0)), std::vector<char>(n)};
    res.ways[d.source] = Count(1);
    for (int u = 0; u < n; ++u)
        if (!indegree[u]) q.push_back(u);
    for (std::size_t i = 0; i < q.size(); ++i) {
        int u = q[i];
        for_tight(u, [&](int v) {
            res.ways[v] = res.ways[v] + res.ways[u];
            if (!--indegree[v]) q.push_back(v);
        });
    }
    for (int u = 0; u < n; ++u)
        if (indegree[u]) res.infinite[u] = true;
    return res;
}

} // namespace cp
