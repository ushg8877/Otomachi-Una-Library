// 0-based 无向图，允许自环、平行边和交错删除。每次删除仅移除一份。
// cp::OfflineDynamicConnectivity g(3);
// g.add(0,1); int a=g.query(0,1); g.remove(1,0); int b=g.query(0,1);
// auto ans=g.solve(); // ans[a]==true, ans[b]==false
namespace cp {
// 只记录成功合并，按大小合并而不压缩路径。find/merge O(log n)，撤销一次合并 O(1)。
// cp::RollbackDSU d(3); int t=d.snapshot(); d.merge(1,2); d.rollback(t);
class RollbackDSU {
    std::vector<int> parent;

    struct Change {
        int u, v, old_v;
    };

    std::vector<Change> history;

public:
    explicit RollbackDSU(int n) : parent(n, -1) {}

    int find(int u) const {
        assert(0 <= u && u < int(parent.size()));
        while (parent[u] >= 0)
            u = parent[u];
        return u;
    }

    bool same(int u, int v) const { return find(u) == find(v); }

    int size(int u) const { return -parent[find(u)]; }

    int components() const { return int(parent.size() - history.size()); }

    int snapshot() const { return int(history.size()); }

    bool merge(int u, int v) {
        u = find(u);
        v = find(v);
        if (u == v) return false;
        if (parent[u] > parent[v]) std::swap(u, v);
        history.push_back({u, v, parent[v]});
        parent[u] += parent[v];
        parent[v] = u;
        return true;
    }

    void rollback(int t) {
        assert(0 <= t && t <= snapshot());
        while (snapshot() > t) {
            auto [u, v, old_v] = history.back();
            history.pop_back();
            parent[u] -= old_v;
            parent[v] = old_v;
        }
    }
};

// 时间轴只记录询问。q 次查询、m 段有效边的求解耗时 O((m log(q+1)+q) log(n+1))。
// solve() 可重复调用，solve(visit) 还允许在每个询问访问只读并查集。
class OfflineDynamicConnectivity {
    using Edge = std::pair<int, int>;

    struct Active {
        int start = 0, count = 0;
    };

    struct Interval {
        int l, r;
        Edge edge;
    };

    int n;
    std::map<Edge, Active> active;
    std::vector<Interval> closed;
    std::vector<Edge> queries;

    void check(int u, int v) const {
        assert(0 <= u && u < n && 0 <= v && v < n);
        (void)u;
        (void)v;
    }

    Edge edge(int u, int v) const {
        check(u, v);
        return std::minmax(u, v);
    }

public:
    explicit OfflineDynamicConnectivity(int n) : n(n) { assert(n >= 0); }

    void add(int u, int v) {
        auto& e = active[edge(u, v)];
        // 平行边只在重数从 0 变为 1 时新开一个有效区间。
        if (e.count == 0) e.start = int(queries.size());
        ++e.count;
    }

    bool remove(int u, int v) {
        auto it = active.find(edge(u, v));
        if (it == active.end()) return false;
        auto& e = it->second;
        if (--e.count == 0) {
            int end = int(queries.size());
            if (e.start < end) closed.push_back({e.start, end, it->first});
            active.erase(it);
        }
        return true;
    }

    int query(int u, int v) {
        assert(queries.size() < INT_MAX);
        check(u, v);
        queries.emplace_back(u, v);
        return int(queries.size()) - 1;
    }

    template <class Visit>
    void solve(Visit&& visit) const {
        int q = int(queries.size());
        if (!q) return;
        std::size_t base = 1;
        while (base < queries.size())
            base *= 2;
        std::vector<std::vector<Edge>> tree(base * 2);
        // 边在 [start,end) 中的询问时刻存在，分解为互不相交的线段树节点。
        auto cover = [&](int start, int end, Edge e) {
            if (e.first == e.second) return;
            for (std::size_t l = base + start, r = base + end; l < r; l >>= 1, r >>= 1) {
                if (l & 1) tree[l++].push_back(e);
                if (r & 1) tree[--r].push_back(e);
            }
        };
        for (const auto& span : closed)
            cover(span.l, span.r, span.edge);
        for (const auto& [e, state] : active)
            cover(state.start, q, e);
        RollbackDSU dsu(n);
        auto dfs = [&](auto&& self, std::size_t i) -> void {
            // 离开节点时回到父节点的状态，兄弟区间互不影响。
            int old = dsu.snapshot();
            for (auto [u, v] : tree[i])
                dsu.merge(u, v);
            if (i < base) {
                self(self, i * 2);
                self(self, i * 2 + 1);
            } else if (i - base < queries.size()) {
                int t = int(i - base);
                auto [u, v] = queries[t];
                visit(t, u, v, std::as_const(dsu));
            }
            dsu.rollback(old);
        };
        dfs(dfs, 1);
    }

    std::vector<bool> solve() const {
        std::vector<bool> result(queries.size());
        solve([&](int t, int u, int v, const RollbackDSU& dsu) { result[t] = dsu.same(u, v); });
        return result;
    }
};
} // namespace cp
