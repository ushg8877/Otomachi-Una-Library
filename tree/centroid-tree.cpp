////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/centroid-tree.cpp
//
////////////////////////////////////////////////////////////////
struct CentroidTree {
    struct edge {
        int v;
        ll w;
    };

    int n = 0, m = 0, rt = 0;
    vector<vector<edge>> edg;
    // All IDs are original vertices; siz[u] is its component size at removal.
    vector<int> ff, dep, siz, order;
    // dis[dep[c]][u] is dist(u,c) only for centroid ancestors c of u.
    vector<vector<ll>> dis;

private:
    vector<int> par, sz, q;
    vector<char> vis;

    int centroid(int u) {
        q.clear();
        q.push_back(u);
        par[u] = 0;
        sz[u] = -1;
        for (int i = 0; i < (int)q.size(); i++) {
            int x = q[i];
            siz[x] = 1;
            for (auto [v, w] : edg[x])
                if (v != par[x] && !vis[v]) {
                    assert(sz[v] != -1);
                    sz[v] = -1;
                    par[v] = x;
                    q.push_back(v);
                }
        }
        int s = q.size(), best = s, c = 0;
        for (int i = s - 1; i >= 0; i--) {
            int x = q[i], p = par[x];
            sz[x] = max(sz[x], s - siz[x]);
            if (sz[x] < best) {
                best = sz[x];
                c = x;
            }
            if (p) {
                siz[p] += siz[x];
                sz[p] = max(sz[p], siz[x]);
            }
        }
        return c;
    }

public:
    // Vertices 1..n; clear edges and all preprocessing.
    void setN(int _n) {
        assert(1 <= _n && _n < INT_MAX);
        n = _n;
        m = rt = 0;
        edg.assign(n + 1, {});
        dis.clear();
        order.clear();
        order.reserve(n);
        ff.assign(n + 1, 0);
        dep.assign(n + 1, 0);
        siz.assign(n + 1, 0);
        par.assign(n + 1, 0);
        sz.assign(n + 1, 0);
        vis.assign(n + 1, 0);
        q.clear();
        q.reserve(n);
    }

    void add_edge(int u, int v, ll w = 1) {
        assert(1 <= min(u, v) && max(u, v) <= n && u != v && w >= 0);
        edg[u].push_back({v, w});
        edg[v].push_back({u, w});
        m++;
        rt = 0;
    }

    // Iterative centroid decomposition; no recursion on the original tree.
    void build() {
        assert(n > 0 && m == n - 1);
        rt = 0;
        order.clear();
        dis.clear();
        fill(vis.begin(), vis.end(), 0);
        fill(sz.begin(), sz.end(), 0);
        vector<array<int, 2>> a{{1, 0}};
        while (!a.empty()) {
            auto [u, p] = a.back();
            a.pop_back();
            int c = centroid(u);
            ff[c] = p;
            dep[c] = p ? dep[p] + 1 : 0;
            siz[c] = q.size();
            if (!p) {
                assert(siz[c] == n);
                rt = c;
            }
            vis[c] = 1;
            order.push_back(c);
            if (dep[c] == (int)dis.size()) dis.emplace_back(n + 1);
            auto& d = dis[dep[c]];
            d[c] = 0;
            par[c] = 0;
            q.clear();
            q.push_back(c);
            for (int i = 0; i < (int)q.size(); i++) {
                int x = q[i];
                for (auto [v, w] : edg[x])
                    if (v != par[x] && !vis[v]) {
                        assert(w <= LLONG_MAX - d[x]);
                        par[v] = x;
                        d[v] = d[x] + w;
                        q.push_back(v);
                    }
            }
            for (auto [v, w] : edg[c])
                if (!vis[v]) a.push_back({v, c});
        }
        assert((int)order.size() == n);
    }

    // Query a distance directly via the first common centroid ancestor. O(log n).
    ll dist(int u, int v) const {
        assert(rt && 1 <= min(u, v) && max(u, v) <= n);
        int x = u, y = v;
        while (dep[x] > dep[y])
            x = ff[x];
        while (dep[y] > dep[x])
            y = ff[y];
        while (x != y) {
            x = ff[x];
            y = ff[y];
        }
        const auto& d = dis[dep[x]];
        assert(d[u] <= LLONG_MAX - d[v]);
        return d[u] + d[v];
    }

    // f(c,d,b): dist(u,c)=d; b=0 iff c=u, otherwise ff[b]=c.
    // Each branch b uses distances to ff[b], not distances to b itself.
    template <typename F>
    void for_path(int u, F&& f) const {
        assert(rt && 1 <= u && u <= n && (int)order.size() == n);
        for (int c = u, b = 0; c; b = c, c = ff[c])
            f(c, dis[dep[c]][u], b);
    }
};

// end for tree/centroid-tree.cpp
/////////////////////////
// !!!!! Input must be a tree, with nonnegative weights and ll distances.
// Call build() before for_path(); rebuild after changing edges. !!!!
