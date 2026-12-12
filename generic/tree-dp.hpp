#pragma once
#include "tree-path.hpp"

namespace cp {
// 动态树形 DP。每个点的转移为 M，沿重链自上向下的转移积写作 a+b。
// 常用 M=Transition<MaxPlus<long long>,2>，M{} 是单位矩阵。
// add_light(parent_matrix,parent,child,old,now) 更新一个轻儿子的贡献；
// 初建时 old==nullptr。若问题的轻儿子贡献不能直接求差，可在回调中维护 multiset。
// 构造时传入每点尚未合并轻儿子的矩阵。edit 修改含轻儿子贡献的本地矩阵。
// 例：generic/examples.cpp 的 tree_dp_example 是动态带权独立集，包含构造、改权与查询。
template <class M, class LightUpdate>
class TreeDP {
    TreeLayout t_;
    std::vector<M> local_;
    LightUpdate light_;
    SegTree<M> seg_;

    static std::vector<M> build(const TreeLayout& t, std::vector<M>& local, LightUpdate& light) {
        if (static_cast<int>(local.size()) != t.n) throw std::invalid_argument("one transition per vertex");
        // 重链在 order 中连续。逆序时只需记住下一个顶点到链尾的积。
        std::vector<M> ordered(t.n);
        M suffix{};
        for (auto it = t.order.rbegin(); it != t.order.rend(); ++it) {
            int u = *it, p = t.parent[u];
            ordered[t.dfn[u]] = local[u];
            suffix = t.heavy[u] < 0 ? local[u] : local[u] + suffix;
            if (p != -1 && t.heavy[p] != u) light(local[p], p, u, static_cast<const M*>(nullptr), suffix);
        }
        return ordered;
    }

public:
    TreeDP(TreeLayout t, std::vector<M> local, LightUpdate update)
        : t_(std::move(t)), local_(std::move(local)), light_(std::move(update)),
          seg_(build(t_, local_, light_)) {}

    // 返回 u 到本重链末尾的转移积；以题目的终止向量解出 u 的子树 DP。
    M query(int u) const { return seg_.query(t_.dfn.at(u), t_.chain_end[t_.top[u]]); }

    // 修改一个点。O(log^2 n) 次矩阵合并、O(log n) 次轻儿子贡献替换。
    template <class Edit>
    void modify(int u, Edit edit) {
        edit(local_.at(u));
        for (;;) {
            int h = t_.top[u], p = t_.parent[h];
            if (p == -1) {
                seg_.set(t_.dfn[u], local_[u]);
                break;
            }
            M old = query(h);
            seg_.set(t_.dfn[u], local_[u]);
            M now = query(h);
            light_(local_[p], p, h, &old, now);
            u = p;
        }
    }
};
} // namespace cp
