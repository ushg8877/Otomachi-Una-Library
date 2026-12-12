////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/long-chain-decomposition.cpp
//
////////////////////////////////////////////////////////////////
struct LongChain {
    int n = 0, m = 0, rt = 1, tot = 0;
    vector<vector<int>> edg;
    vector<int> ff, dep, siz, len, hson, top, in, out, dfn, ed;

    // Vertices are 1..n; clears edges and all preprocessing.
    void setN(int _n) {
        assert(1 <= _n && _n < INT_MAX - 1);
        n = _n;
        m = tot = 0;
        rt = 1;
        edg.assign(n + 1, {});
        ff.assign(n + 1, 0);
        dep.assign(n + 1, 0);
        siz.assign(n + 1, 0);
        len.assign(n + 1, 0);
        hson.assign(n + 1, 0);
        top.assign(n + 1, 0);
        in.assign(n + 1, 0);
        out.assign(n + 1, 0);
        dfn.assign(n + 1, 0);
        ed.assign(n + 1, 0);
    }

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

    // O(n) time/space; hson chooses maximum height, len counts vertices.
    // Root depth is 1; subtree u is [in[u],out[u]]. build() keeps the root.
    void build(int root = 0) {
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
            len[u] = len[hson[u]] + 1;
            ed[u] = hson[u] ? ed[hson[u]] : u;
            if (p) {
                siz[p] += siz[u];
                if (len[u] > len[hson[p]]) hson[p] = u;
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
    }

    // O(1) access on the downward longest chain, or 0 when k is out of range.
    int kth_down(int u, int k) const {
        assert(tot == n && 1 <= u && u <= n);
        if (k < 0 || k >= len[u]) return 0;
        return dfn[in[u] + k];
    }
};

// end for tree/long-chain-decomposition.cpp
/////////////////////////
// !!!!! Call build after changing the root or edges. !!!!
