////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/virtual-tree.cpp
//
////////////////////////////////////////////////////////////////
struct VirtualTree {
    int n = 0, rt = 0;
    // Original vertex IDs; vs is in DFS order, ff[rt]=len[rt]=0.
    // key[u] marks input vertices; len[u] is the edge count from ff[u] to u.
    vector<int> vs, ff, len, head, to, nxt;
    vector<char> key;

    // Vertices are 1..n; clears all data. O(n) time and space.
    void setN(int _n) {
        assert(1 <= _n && _n < INT_MAX - 1);
        n = _n;
        rt = 0;
        ff.assign(n + 1, 0);
        len.assign(n + 1, 0);
        head.assign(n + 1, -1);
        key.assign(n + 1, 0);
        vs.clear();
        to.clear();
        nxt.clear();
    }

    // Clear only the current virtual tree; retain buffer capacity. O(vs.size()).
    void set() {
        for (int u : vs) {
            ff[u] = len[u] = key[u] = 0;
            head[u] = -1;
        }
        vs.clear();
        to.clear();
        nxt.clear();
        rt = 0;
    }

    // Return the virtual root, or 0 if empty; repeated input vertices are merged.
    // root=true also keeps tr.rt, without marking it unless it is in a.
    // O(previous size + k log(k+1) + k * LCA cost) time; at most 2*k-1 vertices if k>0.
    // k counts input entries plus the optional root.
    // If the input is already in DFS order the sort is skipped.
    template <class Layout>
    int build(const Layout& tr, vector<int> a, bool root = false) {
        assert(n > 0 && tr.n == n && tr.tot == n);
        set();
        for (int u : a) {
            assert(1 <= u && u <= n);
            key[u] = 1;
        }
        if (root) a.push_back(tr.rt);
        if (a.empty()) return 0;
        auto cmp = [&](int u, int v) {
            return tr.in[u] < tr.in[v];
        };
        if (!is_sorted(a.begin(), a.end(), cmp)) sort(a.begin(), a.end(), cmp);
        a.erase(unique(a.begin(), a.end()), a.end());
        // Process right subtrees first. Popping gives reverse DFS order.
        vector<int> st;
        st.reserve(a.size());
        st.push_back(a.back());
        for (int i = (int)a.size() - 2; i >= 0; i--) {
            int u = a[i], p = tr.lca(u, st.back());
            while (st.size() > 1 && tr.dep[st[st.size() - 2]] >= tr.dep[p]) {
                int v = st.back();
                st.pop_back();
                ff[v] = st.back();
                vs.push_back(v);
            }
            if (st.back() != p) {
                ff[st.back()] = p;
                vs.push_back(st.back());
                st.back() = p;
            }
            if (u != p) st.push_back(u);
        }
        while (st.size() > 1) {
            int v = st.back();
            st.pop_back();
            ff[v] = st.back();
            vs.push_back(v);
        }
        rt = st.back();
        vs.push_back(rt);
        reverse(vs.begin(), vs.end());
        to.reserve(vs.size() - 1);
        nxt.reserve(vs.size() - 1);
        for (int i = 1; i < (int)vs.size(); i++) {
            int u = vs[i], p = ff[u];
            len[u] = tr.dep[u] - tr.dep[p];
            to.push_back(u);
            nxt.push_back(head[p]);
            head[p] = to.size() - 1;
        }
        return rt;
    }

    // Children use original IDs; edge (u,v) has length len[v].
    template <typename F>
    void for_child(int u, F&& f) const {
        assert(1 <= u && u <= n);
        for (int i = head[u]; i != -1; i = nxt[i])
            f(to[i]);
    }

    // Children before parents; suitable for virtual-tree DP.
    template <typename F>
    void for_dp(F&& f) const {
        for (int i = (int)vs.size() - 1; i >= 0; i--)
            f(vs[i]);
    }
};

// end for tree/virtual-tree.cpp
/////////////////////////
// !!!!! Paste tree/heavy-light-decomposition.cpp first.
// Call tr.build() before vt.build(); rebuild both after changing the tree. !!!!
