//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/01-bfs.cpp
//
//////////////////////////////////////////////////////////////////
struct BFS01 {
private:
    int vl = 1, vr = 0;
    vector<int> sources;
    mutable vector<int> pre;
    vector<vector<unsigned>> edg{{}};

public:
    void setRange(int l, int r) {
        auto n = 1LL + r - l;
        assert(0 <= n && n < INT_MAX);
        vl = l;
        vr = r;
        sources.clear();
        edg.assign(n + 1, {});
        pre.clear();
    }

    void setN(int n) { setRange(1, n); }

    int id(int x) const {
        assert(vl <= x && x <= vr);
        return x - vl + 1;
    }

    void setS(int x) {
        int u = id(x);
        if (sources.size() == 1 && sources[0] == u) return;
        sources.assign(1, u);
        pre.clear();
    }

    // 多源最短路，允许重复起点。path(t) 返回从最近起点出发的一条最短路。
    void setS(const vector<int>& start) {
        sources.clear();
        sources.reserve(start.size());
        for (int x : start)
            sources.push_back(id(x));
        pre.clear();
    }

    int new_node() {
        assert(vr < INT_MAX && edg.size() < INT_MAX);
        edg.emplace_back();
        pre.clear();
        return ++vr;
    }

    void add_edge(int u, int v, int w) {
        assert(w == 0 || w == 1);
        edg[id(u)].push_back(2u * id(v) + w);
        pre.clear();
    }

    void add_bi(int u, int v, int w) {
        add_edge(u, v, w);
        add_edge(v, u, w);
    }

    // Distances from the given sources, at d[id(v)] for vertex v. Unreachable: -1. O(n+m).
    vector<int> solve() const {
        pre.assign(edg.size(), 0);
        vector<int> d(edg.size(), -1);
        deque<pair<int, int>> q;
        for (int u : sources)
            if (!pre[u]) {
                pre[u] = -1;
                d[u] = 0;
                q.push_back({0, u});
            }
        while (!q.empty()) {
            auto [dd, u] = q.front();
            q.pop_front();
            if (dd != d[u]) continue;
            for (unsigned e : edg[u]) {
                int v = e >> 1, w = e & 1;
                if (d[v] != -1 && d[v] <= dd + w) continue;
                d[v] = dd + w;
                pre[v] = u;
                if (w)
                    q.push_back({d[v], v});
                else
                    q.push_front({d[v], v});
            }
        }
        return d;
    }

    // Vertices from a source to t, or {} if unreachable. Reuses the last search.
    vector<int> path(int t) const {
        t = id(t);
        if (pre.empty()) solve();
        if (!pre[t]) return {};
        vector<int> a;
        for (int u = t; u > 0; u = pre[u])
            a.push_back(vl + (u - 1));
        reverse(a.begin(), a.end());
        return a;
    }
};

// end for graph/01-bfs.cpp
/////////////////////////
