#pragma once
#include "range.hpp"

namespace cp {
// 根的 parent 为 -1。TreeLayout layout({-1,0,0}); 亦可传入 tree-basic.cpp 的 t.parent。
// 只依赖树的拓扑，迭代 O(n) 建重链与 DFS 序；不保留权值、邻接表。
struct TreeLayout {
    int n = 0, root = -1;
    std::vector<int> parent, depth, size, heavy, top, dfn, order, chain_end;

    explicit TreeLayout(std::vector<int> p)
        : n(static_cast<int>(p.size())), parent(std::move(p)), depth(n), size(n, 1), heavy(n, -1), top(n),
          dfn(n), chain_end(n) {
        if (!n) return;
        // 头插逆序扫描，保留按点号递增的儿子顺序，避免每个点单独分配 vector。
        std::vector<int> head(n, -1), next(n);
        for (int u = n - 1; u >= 0; --u) {
            int v = parent[u];
            if (v == -1 && root == -1)
                root = u;
            else if (0 <= v && v < n) {
                next[u] = head[v];
                head[v] = u;
            } else
                throw std::invalid_argument("expected a single rooted tree");
        }
        if (root == -1) throw std::invalid_argument("missing root");
        std::vector<int> bfs;
        bfs.reserve(n);
        bfs.push_back(root);
        for (std::size_t i = 0; i < bfs.size(); ++i) {
            int u = bfs[i];
            for (int v = head[u]; v != -1; v = next[v]) {
                depth[v] = depth[u] + 1;
                bfs.push_back(v);
            }
        }
        if (static_cast<int>(bfs.size()) != n) throw std::invalid_argument("disconnected or cyclic tree");
        for (int i = n - 1; i > 0; --i) {
            int v = bfs[i], u = parent[v];
            size[u] += size[v];
            if (heavy[u] == -1 || size[v] > size[heavy[u]]) heavy[u] = v;
        }
        auto& heads = bfs;
        heads.clear();
        heads.push_back(root);
        order.reserve(n);
        while (!heads.empty()) {
            int h = heads.back();
            heads.pop_back();
            for (int u = h; u != -1; u = heavy[u]) {
                dfn[u] = static_cast<int>(order.size());
                order.push_back(u);
                top[u] = h;
                chain_end[h] = dfn[u];
                for (int v = head[u]; v != -1; v = next[v])
                    if (v != heavy[u]) heads.push_back(v);
            }
        }
    }

    // 从流读取 n-1 条无向边；root 始终用内部点号，off 仅用于输入端点。
    static TreeLayout read_edges(int n, int root = 0, int off = 1, std::istream& in = std::cin) {
        if (n < 1 || root < 0 || root >= n) throw std::invalid_argument("invalid tree size or root");
        std::vector<std::vector<int>> adj(n);
        for (int i = 1; i < n; ++i) {
            long long a, b;
            if (!(in >> a >> b) || a < off || a >= static_cast<long long>(off) + n || b < off ||
                b >= static_cast<long long>(off) + n)
                throw std::invalid_argument("invalid tree edge");
            int u = static_cast<int>(a - off), v = static_cast<int>(b - off);
            adj[u].push_back(v);
            adj[v].push_back(u);
        }
        std::vector<int> p(n, -2), q{root};
        p[root] = -1;
        for (std::size_t i = 0; i < q.size(); ++i)
            for (int v : adj[q[i]])
                if (p[v] == -2) {
                    p[v] = q[i];
                    q.push_back(v);
                }
        return TreeLayout(std::move(p));
    }
};

namespace tree_detail {
// 同时保存原向和反向的顶点序列积；单点的 Info 无需实现 reverse()。
template <class Info>
struct Both {
    Info forward{}, backward{};

    friend Both operator+(const Both& a, const Both& b) {
        return {a.forward + b.forward, b.backward + a.backward};
    }
};
} // namespace tree_detail

// 点值按原点号传入；query(u,v) 严格按 u 到 v 的顺序，两端均计。
// HLD<int> h(TreeLayout({-1,0,0}),{2,3,5}); h.set(0,7); // h.query(1,2)==15
template <class Info>
class HLD {
    using Both = tree_detail::Both<Info>;
    TreeLayout t_;
    SegTree<Both> seg_;

    static std::vector<Both> arrange(const TreeLayout& t, const std::vector<Info>& v) {
        assert(static_cast<int>(v.size()) == t.n);
        std::vector<Both> out;
        out.reserve(t.n);
        for (int u : t.order)
            out.push_back({v[u], v[u]});
        return out;
    }

public:
    HLD(TreeLayout tree, const std::vector<Info>& values) : t_(std::move(tree)), seg_(arrange(t_, values)) {}

    void set(int u, const Info& x) { seg_.set(t_.dfn.at(u), Both{x, x}); }

    Info subtree(int u) const {
        int l = t_.dfn.at(u);
        return seg_.query(l, l + t_.size[u] - 1).forward;
    }

    // O(log^2 n) 次合并。edges=true 时，边值放在较深端，跳过 LCA。
    Info query(int u, int v, bool edges = false) const {
        assert(0 <= u && u < t_.n && 0 <= v && v < t_.n);
        Info left{}, right{};
        while (t_.top[u] != t_.top[v]) {
            int a = t_.top[u], b = t_.top[v];
            if (t_.depth[a] >= t_.depth[b]) {
                left = left + seg_.query(t_.dfn[a], t_.dfn[u]).backward;
                u = t_.parent[a];
            } else {
                right = seg_.query(t_.dfn[b], t_.dfn[v]).forward + right;
                v = t_.parent[b];
            }
        }
        if (u != v || !edges) {
            if (t_.depth[u] >= t_.depth[v])
                left = left + seg_.query(t_.dfn[v] + edges, t_.dfn[u]).backward;
            else
                left = left + seg_.query(t_.dfn[u] + edges, t_.dfn[v]).forward;
        }
        return left + right;
    }
};

// 静态树上倍增：预处理 O(n log n)，每次查询 O(log n)。同样支持非交换 Info。
// BinaryLift<int> b(TreeLayout({-1,0,0}),{2,3,5}); // b.query(1,2)==10，b.lca(1,2)==0
template <class Info>
class BinaryLift {
    using Both = tree_detail::Both<Info>;
    int n_;
    std::vector<int> depth_;
    std::vector<Info> value_;
    std::vector<std::vector<int>> up_;
    std::vector<std::vector<Both>> data_;

    Both climb(int u, int count) const {
        Both acc{};
        for (int i = 0; count; count >>= 1, ++i)
            if (count & 1) {
                acc = acc + data_[i][u];
                u = up_[i][u];
            }
        return acc;
    }

public:
    BinaryLift(const TreeLayout& t, std::vector<Info> values)
        : n_(t.n), depth_(t.depth), value_(std::move(values)) {
        assert(static_cast<int>(value_.size()) == n_);
        // 浅树只建查询用得到的层，星形树只需一层。
        int height = n_ ? *std::max_element(depth_.begin(), depth_.end()) : 0;
        int levels = 1;
        while ((1LL << levels) <= height)
            ++levels;
        up_.assign(levels, std::vector<int>(n_ + 1, n_));
        data_.resize(levels);
        for (auto& row : data_)
            row.resize(n_ + 1);
        for (int u = 0; u < n_; ++u) {
            up_[0][u] = t.parent[u] < 0 ? n_ : t.parent[u];
            data_[0][u] = {value_[u], value_[u]};
        }
        for (int k = 1; k < levels; ++k)
            for (int u = 0; u < n_; ++u) {
                int p = up_[k - 1][u];
                up_[k][u] = up_[k - 1][p];
                data_[k][u] = data_[k - 1][u] + data_[k - 1][p];
            }
    }

    int kth_ancestor(int u, int k) const {
        if (k < 0 || k > depth_.at(u)) return -1;
        for (int i = 0; k; k >>= 1, ++i)
            if (k & 1) u = up_[i][u];
        return u;
    }

    int lca(int u, int v) const {
        if (depth_.at(u) < depth_.at(v)) std::swap(u, v);
        u = kth_ancestor(u, depth_[u] - depth_[v]);
        if (u == v) return u;
        for (int i = static_cast<int>(up_.size()) - 1; i >= 0; --i)
            if (up_[i][u] != up_[i][v]) {
                u = up_[i][u];
                v = up_[i][v];
            }
        return up_[0][u];
    }

    Info query(int u, int v, bool edges = false) const {
        int p = lca(u, v);
        Info a = climb(u, depth_[u] - depth_[p]).forward;
        Info b = climb(v, depth_[v] - depth_[p]).backward;
        return edges ? a + b : (a + value_[p]) + b;
    }
};
} // namespace cp
