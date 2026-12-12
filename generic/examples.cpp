// 从库根目录运行：g++ -std=c++17 -O2 generic/examples.cpp -o examples
#include <bits/stdc++.h>
#include "algebra.hpp"
#include "dsu.hpp"
#include "divide-fold.hpp"
#include "dynamic-tree.hpp"
#include "fold-queue.hpp"
#include "group-range.hpp"
#include "tree-dp.hpp"
#include "semiring.hpp"
#include "shortest-path.hpp"
#include "sequence.hpp"

namespace {
using namespace cp;

void range_example() {
    FoldQueue<std::string> q;
    q.push("a");
    q.push("b");
    q.pop();
    q.push("c");
    assert(q.fold() == "bc");
    using I = MaxSubarrayInfo<int>;
    SegTree<I> seg(std::vector<I>{I(-3), I(4), I(-1), I(2)});
    assert(seg.query(0, 3).best == 5);
    using Sum = RangeSumInfo<long long>;
    using Tag = AffineTag<long long>;
    LazySegTree<Sum, Tag> lazy(std::vector<Sum>{Sum(2), Sum(3), Sum(1)});
    lazy.apply(0, 2, {2, 1});
    lazy.apply(0, 2, {3, 4}); // [19,25,13]
    assert(lazy.find_first(1, 2, [](const Sum& s) { return s.sum >= 30; }) == 2);
    assert(lazy.find_last(0, 2, [](const Sum& s) { return s.sum >= 30; }) == 1);
    Tag t{2, 3};
    t.apply(t);
    assert(t.mul == 4 && t.add == 9);
    SparseTable<std::string> st({"ab", "cd", "e"});
    assert(st.query(0, 2) == "abcde");
    PrefixSum<XorGroup<unsigned>> p({{1}, {3}, {7}});
    assert(p.query(1, 2).value == 4);
    Fenwick<int> bit(std::vector<int>{1, 2, 3});
    bit.add(0, 2);
    assert(bit.find_first(0, 2, [](int x) { return x >= 5; }) == 1);
    assert(divide_fold(0, 2, [](int i) { return std::to_string(i); }) == "012");
}

void dsu_example() {
    struct Bag {
        int size = 1, sum = 0;

        void merge(Bag& b) {
            size += b.size;
            sum += b.sum;
        }
    };

    std::vector<Bag> bags{{1, 3}, {1, 2}, {1, 6}};
    MergeDSU<Bag> d(bags);
    d.merge(2, 0);
    assert(d.info(0).sum == 9);
    std::vector<int> ans(3);
    subtree_merge({-1, 0, 0}, bags, [&](int u, const Bag& b) { ans[u] = b.sum; });
    assert(ans[0] == 11);
    PotentialDSU<ModAddGroup<7>> pot(3);
    pot.link(0, 1, ModAddGroup<7>(5));
    pot.link(1, 2, ModAddGroup<7>(4));
    assert(pot.diff(0, 2)->value() == 2);
    assert(pot.merge(0, 2, ModAddGroup<7>(3)) == ConstraintResult::conflict);
}

void tree_example() {
    TreeLayout tree({-1, 0, 0});
    std::vector<std::string> label{"a", "b", "c"};
    HLD<std::string> h(tree, label);
    BinaryLift<std::string> b(tree, label);
    assert(h.query(2, 1) == "cab" && b.query(1, 2) == "bac");
    using S = RangeSumInfo<int>;
    using T = AffineTag<int>;
    std::vector<S> a{S(2), S(5)};
    FHQTreap<S, T> treap(a);
    treap.reverse(0, 1);
    assert(treap.query(0, 0).sum == 5);
    Splay<S, T> splay(a);
    splay.apply(0, 1, {2, 3});
    assert(splay.query(0, 1).sum == 20);
    LinkCutTree<S, T> forest(a);
    forest.link(0, 1);
    forest.apply_path(1, 0, {1, 2});
    assert(forest.query_path(0, 1).sum == 11);
}

// 最大权独立集。列向量的两行分别表示不选、选当前点。每个轻儿子 v 给这两行
// 分别贡献 max(dp[v][0],dp[v][1]) 与 dp[v][0]，重儿子通过矩阵乘法合并。
void tree_dp_example() {
    using Z = MaxPlus<long long>;
    using M = Transition<Z, 2>;
    auto single = [](long long w) {
        M m = M::zero();
        m[0][0] = m[0][1] = Z(0);
        m[1][0] = Z(w);
        return m;
    };
    auto light = [](M& p, int, int, const M* old, const M& now) {
        auto best = [](const M& x) {
            return std::max(x[0][0].value, x[1][0].value);
        };
        long long a = best(now) - (old ? best(*old) : 0);
        long long b = now[0][0].value - (old ? (*old)[0][0].value : 0);
        p[0][0].value += a;
        p[0][1].value += a;
        p[1][0].value += b;
    };
    TreeDP dp(TreeLayout({-1, 0, 0}), std::vector<M>{single(5), single(4), single(4)}, light);
    auto m = dp.query(0);
    assert(std::max(m[0][0].value, m[1][0].value) == 8);
    dp.modify(0, [](M& v) { v[1][0].value += 5; }); // 根的权从 5 改成 10
    m = dp.query(0);
    assert(std::max(m[0][0].value, m[1][0].value) == 10);
}

void graph_example() {
    using D = AdditiveDist<long long>;
    std::vector<std::vector<PathEdge<int>>> g{{{1, 0}, {2, 1}}, {{2, 1}}, {}};
    auto labels = dijkstra<D>(g, 0);
    assert(count_optimal_walks<int>(g, labels).ways[2] == 2);
    assert(zero_one_bfs<D>(g, 0, [](auto e) { return e.w; }).dist[2].value == 1);
    assert(spfa<D>(g, 0)->dist[2].value == 1);
    using M = Transition<MinPlus<int>, 2>;
    auto step = M::zero();
    step[0][1] = MinPlus<int>(3);
    step[1][0] = MinPlus<int>(2);
    SegTree<M> ddp(std::vector<M>{step, step});
    assert(ddp.query(0, 1)[0][0].value == 5);
}

void sequence_example() {
    Sequence<int> a{3, 1, 2, 1};
    auto ranges = a.build_range_fenwick();
    ranges.add(1, 3, 2);
    assert(ranges.query(0, 3) == 13);
    auto squares = a.filter([](int x) { return x > 1; }).map([](int x) { return x * x; });
    assert(squares.sum() == 13);
    assert(Sequence<char>("abc").edit_distance(Sequence<char>("xyz"), 1) == 2);
    assert(a.inversions() == 4 && a.lis().length == 2);
    assert(a.prev_smaller(false) == std::vector<int>({-1, -1, 1, 1}));
    auto kth = a.build_wavelet_matrix();
    assert(kth.kth(0, 3, 2) == 2);
    Sequence<char> text("banana");
    assert(text.kmp_find(Sequence<char>("ana")) == std::vector<int>({1, 3}));
    Sequence<int> fib{0, 1, 1, 2, 3, 5, 8, 13};
    assert(fib.linear_recurrence_kth(10) == 55);
}
} // namespace

int main() {
    range_example();
    dsu_example();
    tree_example();
    tree_dp_example();
    graph_example();
    sequence_example();
}
