////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/centroid-decomposition.cpp
//
////////////////////////////////////////////////////////////////
// Centroid c; c.setN(n); ...; c.DC_build([&](int center){...});
struct Centroid : HLD {
    int crt = 0, cen = 0, tsiz = 0;
    // cfa/cdep: centroid-tree parent/depth, with root crt at depth 0.
    // After DC_build, csiz[u] is its component size; order is a preorder.
    vector<int> cfa, cdep, csiz, msiz, par, order, q;
    vector<char> vis;

    void setN(int _n) {
        HLD::setN(_n);
        crt = cen = tsiz = 0;
        cfa.assign(n + 1, 0);
        cdep.assign(n + 1, 0);
        csiz.assign(n + 1, 0);
        msiz.assign(n + 1, 0);
        par.assign(n + 1, 0);
        vis.assign(n + 1, 0);
        order.clear();
        q.clear();
        order.reserve(n);
        q.reserve(n);
    }

    // Optional: needed only when using lca/dist/kth_anc or DFS intervals.
    void HLD_build(bool fast_lca = true) { HLD::build(0, fast_lca); }

    // Internal: find the centroid of the component containing u.
    int find_centroid(int u) {
        q.clear();
        q.push_back(u);
        par[u] = 0;
        msiz[u] = -1;
        for (int i = 0; i < (int)q.size(); i++) {
            int x = q[i];
            csiz[x] = 1;
            for (int v : edg[x])
                if (v != par[x] && !vis[v]) {
                    assert(msiz[v] != -1);
                    msiz[v] = -1;
                    par[v] = x;
                    q.push_back(v);
                }
        }
        tsiz = q.size();
        cen = 0;
        msiz[0] = tsiz;
        for (int i = tsiz - 1; i >= 0; i--) {
            int x = q[i], p = par[x];
            msiz[x] = max(msiz[x], tsiz - csiz[x]);
            if (msiz[x] < msiz[cen]) cen = x;
            if (p) {
                csiz[p] += csiz[x];
                msiz[p] = max(msiz[p], csiz[x]);
            }
        }
        // At the callback, csiz[v] is the branch size for each live neighbor v.
        if (par[cen]) csiz[par[cen]] = tsiz - csiz[cen];
        csiz[cen] = tsiz;
        return cen;
    }

    // Enumerate a live branch; f(x,p,d), with d the edge distance from u.
    // During DC, use get(v,centroid,f); then d+1 is distance to the centroid.
    template <typename F>
    void get(int u, int fa, F&& f) const {
        assert(1 <= u && u <= n && !vis[u]);
        vector<array<int, 3>> a{{u, fa, 0}};
        for (int i = 0; i < (int)a.size(); i++) {
            auto [x, p, d] = a[i];
            f(x, p, d);
            for (int v : edg[x])
                if (v != p && !vis[v]) a.push_back({v, x, d + 1});
        }
    }

    // O(n log n) plus callback work. No HLD preprocessing is required.
    // f(u) runs before the child components; vis[u]=1, live branches have vis=0.
    template <typename F>
    void DC_build(F&& f) {
        assert(1 <= rt && rt <= n && m == n - 1);
        fill(vis.begin(), vis.end(), 0);
        fill(msiz.begin(), msiz.end(), 0);
        order.clear();
        crt = 0;
        vector<array<int, 2>> a{{rt, 0}};
        while (!a.empty()) {
            auto [x, p] = a.back();
            a.pop_back();
            int u = find_centroid(x);
            if (!p) {
                assert(tsiz == n);
                crt = u;
            }
            cfa[u] = p;
            cdep[u] = p ? cdep[p] + 1 : 0;
            vis[u] = 1;
            order.push_back(u);
            f(u);
            for (int v : edg[u])
                if (!vis[v]) a.push_back({v, u});
        }
        assert((int)order.size() == n);
    }

    // Build only the centroid tree; problem logic belongs in the callback.
    void DC_build() {
        DC_build([](int) {});
    }
};

// end for tree/centroid-decomposition.cpp
/////////////////////////
// !!!!! Paste tree/heavy-light-decomposition.cpp first. !!!!
