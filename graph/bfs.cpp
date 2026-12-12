//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/bfs.cpp
//
//////////////////////////////////////////////////////////////////
struct BFS {
private:
    int vl = 1, vr = 0;
    vector<int> sources;
    mutable vector<int> pre;
    vector<vector<int>> edg{{}};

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

    void add_edge(int u, int v) {
        edg[id(u)].push_back(id(v));
        pre.clear();
    }

    void add_bi(int u, int v) {
        add_edge(u, v);
        add_edge(v, u);
    }

    // Number of edges from the given sources, at d[id(v)] for vertex v. Unreachable: -1. O(n+m).
    vector<int> solve() const {
        pre.assign(edg.size(), 0);
        vector<int> d(edg.size(), -1), q;
        q.reserve(edg.size() - 1);
        for (int u : sources)
            if (!pre[u]) {
                pre[u] = -1;
                d[u] = 0;
                q.push_back(u);
            }
        for (int i = 0; i < (int)q.size(); i++) {
            int u = q[i];
            for (int v : edg[u])
                if (d[v] == -1) {
                    d[v] = d[u] + 1;
                    pre[v] = u;
                    q.push_back(v);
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

// end for graph/bfs.cpp
/////////////////////////
