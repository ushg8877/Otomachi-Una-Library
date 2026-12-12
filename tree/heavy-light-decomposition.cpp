////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/heavy-light-decomposition.cpp
//
////////////////////////////////////////////////////////////////
struct HLD {
    int n = 0, m = 0, rt = 1, tot = 0;
    vector<vector<int>> edg, st;
    vector<int> in, out, siz, ff, dep, dfn, hson, top, ed;

    // Vertices are 1..n; clears edges and all preprocessing.
    void setN(int _n) {
        assert(1 <= _n && _n < INT_MAX - 1);
        n = _n;
        m = tot = 0;
        rt = 1;
        edg.assign(n + 1, {});
        st.clear();
        in.assign(n + 1, 0);
        out.assign(n + 1, 0);
        siz.assign(n + 1, 0);
        ff.assign(n + 1, 0);
        dep.assign(n + 1, 0);
        dfn.assign(n + 1, 0);
        hson.assign(n + 1, 0);
        top.assign(n + 1, 0);
        ed.assign(n + 1, 0);
    }

    // Changing the root invalidates preprocessing; call build again.
    void setRt(int u) {
        assert(1 <= u && u <= n);
        rt = u;
        tot = 0;
    }

    void add_edge(int u, int v) {
        assert(1 <= min(u, v) && max(u, v) <= n && u != v);
        edg[u].push_back(v);
        edg[v].push_back(u);
        m++;
        tot = 0;
    }

    int higher(int x, int y) const { return dep[x] < dep[y] ? x : y; }

    // build() keeps the current root. build(0,false) skips the sparse table:
    // O(n) preprocessing/space and O(log n) LCA instead of O(n log n) and O(1).
    void build(int root = 0, bool fast_lca = true) {
        if (root) setRt(root);
        assert(1 <= rt && rt <= n && m == n - 1);
        tot = 0;
        fill(ff.begin(), ff.end(), -1);
        ff[0] = ff[rt] = 0;
        dep[rt] = 1;
        fill(siz.begin(), siz.end(), 1);
        siz[0] = 0;
        fill(hson.begin(), hson.end(), 0);
        vector<int> q;
        q.reserve(n);
        q.push_back(rt);
        for (int i = 0; i < (int)q.size(); i++) {
            int u = q[i];
            for (int v : edg[u])
                if (v != ff[u]) {
                    assert(ff[v] == -1);
                    ff[v] = u;
                    dep[v] = dep[u] + 1;
                    q.push_back(v);
                }
        }
        assert((int)q.size() == n);
        for (int i = n - 1; i >= 0; i--) {
            int u = q[i], p = ff[u];
            ed[u] = hson[u] ? ed[hson[u]] : u;
            if (p) {
                siz[p] += siz[u];
                if (siz[u] > siz[hson[p]]) hson[p] = u;
            }
        }
        q.clear();
        q.push_back(rt);
        while (!q.empty()) {
            int t = q.back();
            q.pop_back();
            for (int u = t; u; u = hson[u]) {
                top[u] = t;
                in[u] = ++tot;
                dfn[tot] = u;
                out[u] = in[u] + siz[u] - 1;
                if (siz[u] == 1 + siz[hson[u]]) continue;
                for (int i = (int)edg[u].size() - 1; i >= 0; i--) {
                    int v = edg[u][i];
                    if (v != ff[u] && v != hson[u]) q.push_back(v);
                }
            }
        }
        if (!fast_lca) {
            st.clear();
            return;
        }
        st.resize(__lg(n) + 1);
        st[0].resize(n + 1);
        for (int i = 1; i <= n; i++)
            st[0][i] = ff[dfn[i]];
        for (int k = 1; k < (int)st.size(); k++) {
            int len = n - (1 << k) + 1;
            st[k].resize(len + 1);
            for (int i = 1; i <= len; i++)
                st[k][i] = higher(st[k - 1][i], st[k - 1][i + (1 << (k - 1))]);
        }
    }

    // O(1); the shallowest parent in DFS order (in[x],in[y]] is their LCA.
    int lca(int x, int y) const {
        assert(tot == n && 1 <= min(x, y) && max(x, y) <= n);
        if (x == y) return x;
        if (st.empty()) {
            while (top[x] != top[y]) {
                if (dep[top[x]] < dep[top[y]]) swap(x, y);
                x = ff[top[x]];
            }
            return higher(x, y);
        }
        x = in[x];
        y = in[y];
        if (x > y) swap(x, y);
        int k = __lg(y - x);
        return higher(st[k][x + 1], st[k][y - (1 << k) + 1]);
    }

    // Number of edges on the path, same complexity as lca().
    int dist(int u, int v) const {
        int p = lca(u, v);
        return (dep[u] - dep[p]) + (dep[v] - dep[p]);
    }

    // O(log n); k=0 returns u, 0<=k<dep[u].
    int kth_anc(int u, int k) const {
        assert(tot == n && 1 <= u && u <= n && 0 <= k && k < dep[u]);
        while (k > dep[u] - dep[top[u]]) {
            k -= dep[u] - dep[top[u]] + 1;
            u = ff[top[u]];
        }
        return dfn[in[u] - k];
    }

    // O(log n): f(l,r) receives closed DFS intervals, without path direction.
    // edge=true stores edge (ff[u],u) at in[u] and excludes the LCA.
    template <typename F>
    void for_path(int x, int y, F&& f, bool edge = false) const {
        assert(tot == n && 1 <= min(x, y) && max(x, y) <= n);
        while (top[x] != top[y]) {
            if (dep[top[x]] < dep[top[y]]) swap(x, y);
            f(in[top[x]], in[x]);
            x = ff[top[x]];
        }
        if (dep[x] > dep[y]) swap(x, y);
        if (in[x] + edge <= in[y]) f(in[x] + edge, in[y]);
    }

    // Same intervals as for_path; subtree u is [in[u],out[u]].
    vector<array<int, 2>> index_of_path(int x, int y, bool edge = false) const {
        vector<array<int, 2>> ans;
        for_path(x, y, [&](int l, int r) { ans.push_back({l, r}); }, edge);
        return ans;
    }

    void output() const {
        cerr << "root = " << rt << '\n';
        for (int u = 1; u <= n; u++)
            for (int v : edg[u])
                if (u < v) cerr << u << ' ' << v << '\n';
        cerr << "dfn-order: ";
        for (int i = 1; i <= n; i++)
            cerr << dfn[i] << " \n"[i == n];
        cerr << "top: ";
        for (int i = 1; i <= n; i++)
            cerr << top[i] << " \n"[i == n];
    }
};

// end for tree/heavy-light-decomposition.cpp
/////////////////////////
// !!!!! Call build after changing the root or edges. !!!!
// !!!!! Path intervals have no direction; use them for commutative merges. !!!!
