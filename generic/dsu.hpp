#pragma once
#include "algebra.hpp"

namespace cp {
// merge(other) 把 other 吸收进当前 Info，并由用户更新 size。other 此后不再被查询。
// struct Bag { int size=1; long long sum=0;
//     void merge(Bag& b) { size+=b.size; sum+=b.sum; } };
// MergeDSU<Bag> d(std::vector<Bag>{{1,3},{1,8}}); d.merge(0,1); // d.info(1).sum == 11
template <class Info>
class MergeDSU {
    std::vector<int> parent_;
    std::vector<Info> data_;
    int components_;

public:
    explicit MergeDSU(std::vector<Info> items)
        : parent_(items.size()), data_(std::move(items)), components_(int(data_.size())) {
        std::iota(parent_.begin(), parent_.end(), 0);
    }

    explicit MergeDSU(int n) : MergeDSU(std::vector<Info>(n)) {}

    int find(int x) {
        assert(0 <= x && x < int(parent_.size()));
        while (x != parent_[x]) {
            parent_[x] = parent_[parent_[x]];
            x = parent_[x];
        }
        return x;
    }

    bool merge(int u, int v) {
        u = find(u);
        v = find(v);
        if (u == v) return false;
        if (data_[u].size < data_[v].size) std::swap(u, v);
        data_[u].merge(data_[v]);
        parent_[v] = u;
        --components_;
        return true;
    }

    const Info& info(int u) { return data_[find(u)]; }

    bool same(int u, int v) { return find(u) == find(v); }

    int components() const { return components_; }
};

// 维护约束 value[v]-value[u]=w。diff(u,v) 返回该差值，尚未连通时为 nullopt。
// PotentialDSU<long long> d(3); d.merge(0,1,5); d.merge(1,2,-2); // *d.diff(0,2)==3
// merge 区分新增、冗余、一致性冲突。只有检查已有约束需要比较群元素，可传自定义 Eq。
enum class ConstraintResult { joined, consistent, conflict };

template <class Group, class Eq = std::equal_to<Group>>
class PotentialDSU {
    std::vector<int> parent_;  // 根存负的集合大小
    std::vector<Group> delta_; // value[u]-value[parent[u]]
    Eq eq_;

    void join_roots(int a, int b, Group delta) {
        if (parent_[a] > parent_[b]) {
            std::swap(a, b);
            delta = group_sub(Group{}, delta);
        }
        parent_[a] += parent_[b];
        parent_[b] = a;
        delta_[b] = std::move(delta);
    }

public:
    explicit PotentialDSU(int n, Eq eq = {}) : parent_(n, -1), delta_(n), eq_(std::move(eq)) {}

    // 按大小合并保证旧路径深度至多 O(log n)，压缩后均摊 O(alpha(n)) 次群运算。
    int find(int u) {
        assert(0 <= u && u < int(parent_.size()));
        int p = parent_[u];
        if (p < 0) return u;
        if (parent_[p] < 0) return p;
        int root = find(p);
        delta_[u] = group_add(delta_[u], delta_[p]);
        parent_[u] = root;
        return root;
    }

    int size(int u) { return -parent_[find(u)]; }

    bool same(int u, int v) { return find(u) == find(v); }

    std::optional<Group> diff(int u, int v) {
        int a = find(u), b = find(v);
        if (a != b) return std::nullopt;
        return group_sub(delta_[v], delta_[u]);
    }

    // 只连接不同的分量；已经连通返回 false。这个入口不需要 Group 支持 ==。
    bool link(int u, int v, const Group& w) {
        int a = find(u), b = find(v);
        if (a == b) return false;
        join_roots(a, b, group_sub(group_add(delta_[u], w), delta_[v]));
        return true;
    }

    ConstraintResult merge(int u, int v, const Group& w) {
        int a = find(u), b = find(v);
        if (a == b)
            return eq_(group_sub(delta_[v], delta_[u]), w) ? ConstraintResult::consistent
                                                           : ConstraintResult::conflict;
        join_roots(a, b, group_sub(group_add(delta_[u], w), delta_[v]));
        return ConstraintResult::joined;
    }
};

// 树上小并大。parent 用 -1 表示根；允许森林。初始每个点一个 Info。
// 回调时 info 是 u 的整棵子树；需要保存的答案请在回调中取出。工作袋允许只移动。
// subtree_merge(std::vector<int>{-1,0},std::vector<Bag>{{1,3},{1,8}},
//               [&](int u,const Bag& bag){ ans[u]=bag.sum; });
template <class Info, class Visit>
void subtree_merge(const std::vector<int>& parent, std::vector<Info> bags, Visit visit) {
    int n = static_cast<int>(parent.size());
    assert(static_cast<int>(bags.size()) == n);
    std::vector<int> pending(n), ready;
    ready.reserve(n);
    for (int p : parent)
        if (p != -1) {
            assert(p >= 0 && p < n);
            ++pending[p];
        }
    for (int u = 0; u < n; ++u)
        if (!pending[u]) ready.push_back(u);
    for (std::size_t i = 0; i < ready.size(); ++i) {
        int u = ready[i], p = parent[u];
        visit(u, std::as_const(bags[u]));
        if (p == -1) continue;
        if (bags[p].size < bags[u].size) std::swap(bags[p], bags[u]);
        bags[p].merge(bags[u]);
        if (!--pending[p]) ready.push_back(p);
    }
    if (static_cast<int>(ready.size()) != n) throw std::invalid_argument("subtree_merge: cyclic parents");
}
} // namespace cp
