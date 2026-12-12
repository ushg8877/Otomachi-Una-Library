// Tree t(n); t.read_fa(); t.hld_init(0); int p=t.lca(u,v);
// 点编号 0..n-1。read_* 默认将输入的 1..n 转成 0..n-1。
// 加完 n-1 条无向边后调用 hld_init / lca_init / euler_tour 任意一个，均为 O(n)。
// 根深度为 0，parent[root]=-1。子树占 dfn 闭区间 [dfn[u],low[u]]，rnk 是 dfn 的逆。
// 树上距离及直径取边权和，换根 DP 可自定义边转移。所有实际路径权和须在 long long 范围内。
struct Tree {
    using Weight = long long;

    struct Edge {
        int to;
        Weight w;
    };

    int n, m = 0, root = -1;
    vector<vector<Edge>> adj;
    vector<int> parent, depth, sz, heavy, top, dfn, low, rnk, euler;
    vector<Weight> root_dist;

    explicit Tree(int count = 0) : n(count), adj(count) {}

    void resize(int count) { *this = Tree(count); }

    void clear() { resize(0); }

    void add_edge(int u, int v, Weight w = 1) {
        assert(0 <= u && u < n && 0 <= v && v < n && u != v);
        adj[u].push_back({v, w});
        adj[v].push_back({u, w});
        ++m;
        root = -1;
    }

    void read_edge(int count, int off = 1, istream& in = cin) {
        for (int i = 0, u, v; i < count; ++i) {
            in >> u >> v;
            add_edge(u - off, v - off);
        }
    }

    void read_wedge(int count, int off = 1, istream& in = cin) {
        for (int i = 0, u, v; i < count; ++i) {
            Weight w;
            in >> u >> v >> w;
            add_edge(u - off, v - off, w);
        }
    }

    void read_fa(int off = 1, istream& in = cin) {
        for (int u = 1, p; u < n; ++u) {
            in >> p;
            add_edge(p - off, u);
        }
    }

    void read_wfa(int off = 1, istream& in = cin) {
        for (int u = 1, p; u < n; ++u) {
            Weight w;
            in >> p >> w;
            add_edge(p - off, u, w);
        }
    }

    // 先按父先子后的顺序访问，逆序求子树大小，再逐条铺开重链。
    // 每条重链和每棵子树都占连续区间，heads 保存待访问的重链链头。
    void hld_init(int rt = 0) {
        assert(0 <= rt && rt < n && m == n - 1);
        root = rt;
        parent.assign(n, -2);
        parent[rt] = -1;
        depth.assign(n, 0);
        root_dist.assign(n, 0);
        vector<int> order;
        order.reserve(n);
        order.push_back(rt);
        for (size_t i = 0; i < order.size(); ++i) {
            int u = order[i];
            for (auto [v, w] : adj[u])
                if (v != parent[u]) {
                    assert(parent[v] == -2);
                    parent[v] = u;
                    depth[v] = depth[u] + 1;
                    root_dist[v] = root_dist[u] + w;
                    order.push_back(v);
                }
        }
        assert(int(order.size()) == n);
        sz.assign(n, 1);
        heavy.assign(n, -1);
        for (int i = n - 1; i > 0; --i) {
            int u = order[i], p = parent[u];
            sz[p] += sz[u];
            if (heavy[p] < 0 || sz[u] > sz[heavy[p]]) heavy[p] = u;
        }
        top.resize(n);
        dfn.resize(n);
        low.resize(n);
        rnk.clear();
        rnk.reserve(n);
        auto& heads = order;
        heads.clear();
        heads.push_back(rt);
        while (!heads.empty()) {
            int h = heads.back();
            heads.pop_back();
            for (int u = h; u != -1; u = heavy[u]) {
                top[u] = h;
                dfn[u] = int(rnk.size());
                low[u] = dfn[u] + sz[u] - 1;
                rnk.push_back(u);
                for (auto [v, w] : adj[u])
                    if (parent[v] == u && v != heavy[u]) heads.push_back(v);
            }
        }
        // 按重儿子优先的 DFS 序补回溯步，euler 共 2n-1 项。
        euler.clear();
        euler.reserve(2ULL * n - 1);
        euler.push_back(rt);
        int last = rt;
        for (int i = 1; i < n; ++i) {
            int v = rnk[i];
            while (last != parent[v]) {
                last = parent[last];
                euler.push_back(last);
            }
            euler.push_back(v);
            last = v;
        }
        while (last != rt) {
            last = parent[last];
            euler.push_back(last);
        }
    }

    void lca_init(int rt = 0) { hld_init(rt); }

    void euler_tour(int rt = 0) { hld_init(rt); }

    bool is_ancestor(int u, int v) const {
        assert(root >= 0);
        return dfn[u] <= dfn[v] && dfn[v] <= low[u];
    }

    int lca(int u, int v) const {
        assert(root >= 0);
        while (top[u] != top[v]) {
            if (depth[top[u]] < depth[top[v]]) swap(u, v);
            u = parent[top[u]];
        }
        return depth[u] < depth[v] ? u : v;
    }

    Weight dist(int u, int v) const {
        int p = lca(u, v);
        return Weight((__int128)root_dist[u] + root_dist[v] - 2 * (__int128)root_dist[p]);
    }

    // k 计边，k=0 返回 u，越界返回 -1。
    int kth_ancestor(int u, int k) const {
        assert(root >= 0);
        if (k < 0 || k > depth[u]) return -1;
        while (k > depth[u] - depth[top[u]]) {
            k -= depth[u] - depth[top[u]] + 1;
            u = parent[top[u]];
        }
        return rnk[dfn[u] - k];
    }

    int jump(int u, int v, int k) const {
        int p = lca(u, v), first = depth[u] - depth[p], len = first + (depth[v] - depth[p]);
        if (k < 0 || k > len) return -1;
        return k <= first ? kth_ancestor(u, k) : kth_ancestor(v, len - k);
    }

    // 临时把 rt 当根，无需重建重链剖分。单次 O(log n)。
    int rooted_lca(int u, int v, int rt) const {
        int a = lca(u, v), b = lca(u, rt), c = lca(v, rt);
        return a == b ? c : a == c ? b : a;
    }

    int rooted_size(int u, int rt) const {
        if (u == rt) return n;
        if (!is_ancestor(u, rt)) return sz[u];
        return n - sz[kth_ancestor(rt, depth[rt] - depth[u] - 1)];
    }

    // 按 u 到 v 的行走顺序返回 dfn 闭区间，端点递减表示倒序。
    // edge=true 时以较深端点代表边，略过 LCA。
    vector<pair<int, int>> get_path_segments(int u, int v, bool edge = false) const {
        assert(root >= 0);
        vector<pair<int, int>> left, right;
        while (top[u] != top[v]) {
            if (depth[top[u]] >= depth[top[v]]) {
                left.push_back({dfn[u], dfn[top[u]]});
                u = parent[top[u]];
            } else {
                right.push_back({dfn[top[v]], dfn[v]});
                v = parent[top[v]];
            }
        }
        if (u != v || !edge) {
            if (depth[u] >= depth[v])
                left.push_back({dfn[u], dfn[v] + edge});
            else
                right.push_back({dfn[u] + edge, dfn[v]});
        }
        left.insert(left.end(), right.rbegin(), right.rend());
        return left;
    }

    // ---------------- 虚树与换根 DP ----------------
    struct VirtualTree {
        // vertex 保留原点号，parent 存 vertex 内下标，根为 -1。weight 为向父亲的距离。
        vector<int> vertex, parent;
        vector<Weight> weight;
    };

    // O(k log k + k log n)；自动补 LCA，合并重复点。
    VirtualTree build_virtual_tree(vector<int> a) const {
        assert(root >= 0);
        auto by_dfn = [&](int u, int v) {
            return dfn[u] < dfn[v];
        };
        sort(a.begin(), a.end(), by_dfn);
        int k = int(a.size());
        for (int i = 1; i < k; ++i)
            a.push_back(lca(a[i - 1], a[i]));
        sort(a.begin(), a.end(), by_dfn);
        a.erase(unique(a.begin(), a.end()), a.end());
        VirtualTree vt{move(a), {}, {}};
        vector<int> st;
        for (int i = 0; i < int(vt.vertex.size()); ++i) {
            int u = vt.vertex[i];
            while (!st.empty() && !is_ancestor(vt.vertex[st.back()], u))
                st.pop_back();
            vt.parent.push_back(st.empty() ? -1 : st.back());
            vt.weight.push_back(st.empty() ? 0 : root_dist[u] - root_dist[vt.vertex[st.back()]]);
            st.push_back(i);
        }
        return vt;
    }

    // 换根 DP，邻居贡献严格按 adj[u] 顺序相加，Info{} 为单位元。
    // finish(sum,u) 加入点 u；lift(value,from,to,w) 把一侧的结果沿边传给另一侧。
    // 两次迭代遍历，O(n) 次合并、O(n) 空间；返回以每个点为根的答案。
    // 例：各点到最远点的距离（允许选自己）。
    // struct Far { long long d=0; Far operator+(Far b)const{return {max(d,b.d)};} };
    // auto ans=t.rerooting<Far>([](Far x,int){return x;},
    //     [](Far x,int,int,long long w){return Far{x.d+w};});
    template <class Info, class Finish, class Lift>
    vector<Info> rerooting(Finish finish, Lift lift) const {
        assert(root >= 0);
        // down[u] 是 u 传给父亲的贡献。正向处理 u 前，ans[u] 暂存父亲传来的贡献。
        vector<Info> down(n), ans(n), prefix;
        for (auto it = rnk.rbegin(); it != rnk.rend(); ++it) {
            int u = *it;
            Info sum{};
            Weight w = 0;
            for (auto e : adj[u]) {
                if (e.to == parent[u])
                    w = e.w;
                else
                    sum = sum + down[e.to];
            }
            if (u != root) down[u] = lift(finish(sum, u), u, parent[u], w);
        }
        for (int u : rnk) {
            const auto& edges = adj[u];
            int k = int(edges.size());
            prefix.resize(k + 1);
            auto contribution = [&](int v) -> const Info& {
                return v == parent[u] ? ans[u] : down[v];
            };
            for (int i = 0; i < k; ++i)
                prefix[i + 1] = prefix[i] + contribution(edges[i].to);
            Info suffix{};
            for (int i = k - 1; i >= 0; --i) {
                auto [v, w] = edges[i];
                if (v != parent[u]) ans[v] = lift(finish(prefix[i] + suffix, u), u, v, w);
                suffix = contribution(v) + suffix;
            }
            ans[u] = finish(prefix[k], u);
        }
        return ans;
    }

    // ---------------- 重心、直径与分治 ----------------
    // 重心按点数判断，O(n)，返回全部重心。
    vector<int> tree_centroids() const {
        assert(root >= 0);
        vector<int> res;
        for (int u = 0; u < n; ++u) {
            int biggest = n - sz[u];
            if (heavy[u] != -1) biggest = max(biggest, sz[heavy[u]]);
            if (biggest <= n / 2) res.push_back(u);
        }
        return res;
    }

    struct Diameter {
        Weight length;
        int u, v;
        vector<int> path;
    };

    // O(n)，允许负权。n>1 时两端点不同；n=1 时返回长度 0。
    Diameter tree_diameter() const {
        assert(root >= 0);
        if (n == 1) return {0, root, root, {root}};
        vector<Weight> down(n, 0);
        vector<int> end(n);
        iota(end.begin(), end.end(), 0);
        Diameter best{0, -1, -1, {}};
        for (auto it = rnk.rbegin(); it != rnk.rend(); ++it) {
            int u = *it;
            for (auto [v, w] : adj[u])
                if (parent[v] == u) {
                    Weight branch = w + down[v], len = branch + down[u];
                    if (best.u < 0 || len > best.length) best = {len, end[u], end[v], {}};
                    if (branch > down[u]) {
                        down[u] = branch;
                        end[u] = end[v];
                    }
                }
        }
        for (auto [a, b] : get_path_segments(best.u, best.v)) {
            for (int i = a;; i += (a < b ? 1 : -1)) {
                best.path.push_back(rnk[i]);
                if (i == b) break;
            }
        }
        return best;
    }

    struct LongChains {
        vector<int> child, top, height;
    };

    // O(n)。返回按子树高度选长儿子的链，height 计点；HLD 查询仍可使用。
    LongChains long_chain_init(int rt = 0) {
        if (root != rt) hld_init(rt);
        LongChains lc{vector<int>(n, -1), vector<int>(n), vector<int>(n, 1)};
        for (auto it = rnk.rbegin(); it != rnk.rend(); ++it) {
            int u = *it, p = parent[u];
            if (p != -1 && lc.height[u] + 1 > lc.height[p]) {
                lc.height[p] = lc.height[u] + 1;
                lc.child[p] = u;
            }
        }
        for (int u : rnk) {
            int p = parent[u];
            lc.top[u] = (p == -1 || lc.child[p] != u) ? u : lc.top[p];
        }
        return lc;
    }

    // O(n log n)。返回点分树父亲，点分树根的父亲为 -1。
    vector<int> centroid_decomposition() const {
        assert(root >= 0);
        vector<int> centroid_parent(n, -1), local_parent(n), subtree_size(n), order;
        order.reserve(n);
        vector<char> removed(n);
        vector<pair<int, int>> todo{{root, -1}};
        while (!todo.empty()) {
            auto [start, parent_center] = todo.back();
            todo.pop_back();
            order.clear();
            order.push_back(start);
            local_parent[start] = -1;
            for (size_t i = 0; i < order.size(); ++i) {
                int u = order[i];
                subtree_size[u] = 1;
                for (auto [v, w] : adj[u])
                    if (v != local_parent[u] && !removed[v]) {
                        local_parent[v] = u;
                        order.push_back(v);
                    }
            }
            int total = int(order.size()), center = start;
            for (int i = total - 1; i >= 0; --i) {
                int u = order[i], biggest = total - subtree_size[u];
                for (auto [v, w] : adj[u])
                    if (!removed[v] && v != local_parent[u]) biggest = max(biggest, subtree_size[v]);
                if (biggest <= total / 2) center = u;
                if (local_parent[u] != -1) subtree_size[local_parent[u]] += subtree_size[u];
            }
            centroid_parent[center] = parent_center;
            removed[center] = true;
            for (auto [v, w] : adj[center])
                if (!removed[v]) todo.push_back({v, center});
        }
        return centroid_parent;
    }

    // O(n log n) 次 update(u,+1/-1)，answer(u) 时恰好保留 u 子树。初态及结束均为空。
    template <class Update, class Answer>
    void dsu_on_tree(Update update, Answer answer) const {
        assert(root >= 0);

        // 每个点按「处理并清空轻儿子、保留重儿子、补回轻儿子」的顺序执行。
        // 显式栈后进先出，因此压栈顺序与执行顺序相反。
        struct Job {
            int u;
            bool keep, finish;
        };

        vector<Job> todo{{root, false, false}};
        while (!todo.empty()) {
            auto [u, keep, finish] = todo.back();
            todo.pop_back();
            if (!finish) {
                todo.push_back({u, keep, true});
                if (heavy[u] != -1) todo.push_back({heavy[u], true, false});
                for (auto [v, w] : adj[u])
                    if (parent[v] == u && v != heavy[u]) todo.push_back({v, false, false});
                continue;
            }
            update(u, 1);
            for (auto [v, w] : adj[u])
                if (parent[v] == u && v != heavy[u])
                    for (int i = dfn[v]; i <= low[v]; ++i)
                        update(rnk[i], 1);
            answer(u);
            if (!keep)
                for (int i = dfn[u]; i <= low[u]; ++i)
                    update(rnk[i], -1);
        }
    }

    // ---------------- 树形哈希与 Prüfer 序列 ----------------
    // O(n) 的无标号树形哈希，忽略边权。哈希相同有碰撞可能。
    // tree_hash(rt) 视 rt 为根；tree_hash() 比较无根树（取重心作为候选根）。
    using Hash = unsigned long long;

    static Hash mix(Hash x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    Hash tree_hash(int rt) const {
        assert(root >= 0 && 0 <= rt && rt < n);
        vector<int> par(n, -1), order{rt};
        for (size_t i = 0; i < order.size(); ++i) {
            int u = order[i];
            for (auto [v, w] : adj[u])
                if (v != par[u]) {
                    par[v] = u;
                    order.push_back(v);
                }
        }
        vector<Hash> h(n, 1);
        for (int i = n - 1; i > 0; --i) {
            int u = order[i];
            h[par[u]] += mix(h[u]);
        }
        return mix(h[rt]);
    }

    Hash tree_hash() const {
        Hash h = ~Hash(0);
        for (int c : tree_centroids())
            h = min(h, tree_hash(c));
        return h;
    }

    // Prüfer 编解码均为 O(n)。始终移除最小叶子，最后剩余的两点中一定有 n-1。
    // 指针只前进；唯有刚降为叶子的点可能小于已经扫过的所有候选。
    vector<int> to_prufer() const {
        assert(root >= 0);
        if (n <= 2) return {};
        vector<int> degree(n), code;
        code.reserve(n - 2);
        for (int u = 0; u < n; ++u)
            degree[u] = int(adj[u].size());
        int ptr = 0;
        while (degree[ptr] != 1)
            ++ptr;
        int leaf = ptr;
        for (int i = 0; i < n - 2; ++i) {
            degree[leaf] = 0;
            for (auto e : adj[leaf])
                if (degree[e.to]) {
                    int u = e.to;
                    code.push_back(u);
                    if (--degree[u] == 1 && u < ptr)
                        leaf = u;
                    else {
                        do {
                            ++ptr;
                        } while (degree[ptr] != 1);
                        leaf = ptr;
                    }
                    break;
                }
        }
        return code;
    }

    // 空序列默认还原两点树。还原单点树请显式传 count=1。
    static Tree from_prufer(const vector<int>& code, int count = -1) {
        if (count == -1) count = int(code.size()) + 2;
        assert(count >= 1 && int(code.size()) == max(0, count - 2));
        Tree t(count);
        if (count == 1) return t;
        vector<int> degree(count, 1);
        for (int u : code) {
            assert(0 <= u && u < count);
            ++degree[u];
        }
        int ptr = 0;
        while (degree[ptr] != 1)
            ++ptr;
        int leaf = ptr;
        for (int u : code) {
            t.add_edge(leaf, u);
            if (--degree[u] == 1 && u < ptr)
                leaf = u;
            else {
                do {
                    ++ptr;
                } while (degree[ptr] != 1);
                leaf = ptr;
            }
        }
        t.add_edge(leaf, count - 1);
        return t;
    }
};

// !!!!! 仅用于非空连通无环树。更换根或修改边后重新调用 hld_init(root)。 !!!!
