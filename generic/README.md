# 泛型模板与序列算法

以 [basic/template.cpp](../basic/template.cpp) 为底稿，在 `main` 前包含所需模块。标准库由底稿统一引入，各模块只包含依赖的库内文件。模板位于 `cp` 命名空间，按 GNU C++17 编译。下标从 0 开始，区间查询使用闭区间。各头文件附有最小示例，也可以编译运行 [examples.cpp](examples.cpp)。

```cpp
#include <bits/stdc++.h>
#include "generic/sequence.hpp"
int main() {
    cp::Sequence<int> a{3, 1, 2, 1};
    auto lis = a.lis();                   // lis.length == 2，lis.indices 给出原下标
    auto wm = a.build_wavelet_matrix();
    int x = wm.kth(0, 3, 2);              // 排序后下标 2 的元素为 2
    auto lazy = a.build_lazy_segtree<cp::RangeSumInfo<long long>, cp::AffineTag<long long>>();
    lazy.apply(0, 1, {2, 3});            // x <- 2*x+3，得到 [9,5,2,1]
    return x == 2 && lazy.query(0, 3).sum == 17 ? 0 : 1;
}
```

## 外部类型的七个约定

- **Info** 的默认值是空聚合，`a+b` 依次接上左段、右段。普通线段树、分治 ST 表、树剖和倍增均支持非交换合并。ST 对每个分治块分别计算后缀和前缀，两段始终不相交。[区间结构](range.hpp) · [树上路径](tree-path.hpp) · [分治折叠](divide-fold.hpp)
- **Info 与 Tag** 分别提供 `apply(t)`。`old.apply(t)` 依次执行原标记和新标记；下传后父节点恢复为 `Tag{}`。区间和的叶子要显式初始化长度 1，单位元的长度为 0。FHQ Treap、Splay 和 LCT 还需 `Info::reverse()`；逐点施加同一个标记须与反转顺序相容。[懒标记线段树](range.hpp) · [序列树与动态树](dynamic-tree.hpp)
- **Abelian Group** 以 `Group{}` 为单位元。合并支持 `+` 或 `+=`，求差支持二元 `-`、`-=` 或一元负号。带权并查集的 `link(u,v,w)` 约束 `value[v]-value[u]=w`；用 `merge` 检查矛盾时还需相等比较或自定义比较器。[树状数组与前缀和](group-range.hpp) · [带权并查集](dsu.hpp)
- **Mergeable Info** 提供 `size` 和 `merge(other)`。模板选择较大的袋子作为接收者，业务侧在合并过程中更新大小。树上小并大用 `subtree_merge(parent,bags,visit)`，在回调中提取每棵子树的答案。[并查集与子树合并](dsu.hpp)
- **Semiring** 提供 `T{}`、`T::one()`、`+` 和 `*`。内置常规算术、min-plus、max-plus 和布尔半环。定长矩阵 `Transition<S,N>` 默认是单位矩阵，`M::zero()` 是全零矩阵。序列动态 DP 用线段树维护转移积，树形动态 DP 更新一个点后向上替换受影响的轻儿子贡献。[半环与转移矩阵](semiring.hpp) · [动态树形 DP](tree-dp.hpp) · [动态尺寸矩阵](../math/matrix.cpp)
- **Dist** 提供 `zero()`、`inf()`、严格弱序 `<` 和 `extend(edge)`，也可外传转移函数。Dijkstra 要求沿边不能变优，0-1 BFS 还要求标号顺序与累计的 1 边数一致。计数先求最优标号，再用 `count_optimal_walks` 沿紧边传播；可达的紧边环及其后继会标为无穷多条最优游走。最短路计数和一般瓶颈距离的适用区别见源码。[广义最短路](shortest-path.hpp)
- **Pred** 是对当前聚合值的单调谓词。`find_first(l,r,pred)` 向右扩大前缀，`find_last(l,r,pred)` 向左扩大后缀。要求谓词随区间扩大只能从假变真，无解返回 `-1`。例如找前缀和首次达到阈值时，可对非负数组使用该二分。[线段树](range.hpp) · [树状数组](group-range.hpp)

[FoldQueue](fold-queue.hpp) 只要求 Info 的单位元和有序合并。例如 `cp::FoldQueue<std::string> q;` 依次压入 "ab"、"c" 后，`q.fold()` 得 "abc"。弹出队首后得到 "c"。

## 群与常用预设

`AddGroup<T>`、`XorGroup<T>`、`ModAddGroup<M>`、`ModMulGroup<M>` 都可传给 Fenwick 或 PotentialDSU。模乘群只接受与模数互质的元素，默认值为 1。`ProductGroup<A,B>` 对两个分量分别做群运算。`PermutationGroup<N>` 是有序复合，`p+q` 表示先做 p 再做 q；可用于线段树或树上路径，N≥3 时不满足阿贝尔群约定。[代数预设](algebra.hpp)

区间常用的幺半群有 `MinInfo`、`MaxInfo`、`GcdInfo`、`LcmInfo`、`BitAndInfo`、`BitOrInfo`，另有非空最大子段和 `MaxSubarrayInfo`。区间仿射变换配 `RangeSumInfo<T>` 与 `AffineTag<T>`，例如 `{2,3}` 表示将每项改为 `2*x+3`。[代数预设](algebra.hpp)

## Sequence 接口速查

基础操作默认在 [basic/template.cpp](../basic/template.cpp) 下编译，标准库头文件由底稿提供。在底稿的 `main` 前粘贴或包含 [basic/sequence.hpp](../basic/sequence.hpp)，即可使用下面的写法。

```cpp
#include "basic/sequence.hpp"
using cp::Sequence;

int main() {
    Sequence<int> a{3, 1, 2};
    a.push_back(1);               // [3, 1, 2, 1]
    auto p = a.prefix_sum();      // [0, 3, 4, 6, 7]
    a.sort();
    a.print();                    // 1 1 2 3
}
```

`Sequence<int> a(n)` 建立 n 个零，`Sequence<int> a{n}` 建立一个值为 n 的元素。类支持下标和范围 for；`sum()` 对空序列返回零，`min()` 和 `max()` 对空序列返回空 optional。`slice(l,r)` 复制闭区间，`filter(pred)` 和 `map(f)` 返回新序列，`fold(init,op)` 从左到右合并。读写可直接传入 [快读快写](../basic/fast-io.cpp) 中的 `input` 和 `output`。下面第 1 至 3 组都是基础成员。

使用第 4 至 9 组时包含 `generic/sequence.hpp`，继续在同一个 `cp::Sequence<T>` 对象上调用。原始数据保存在 `a.a`，建出的索引记录建表时的内容。只用一组扩展时，直接包含该组头文件即可调用对应的 `Sequence` 成员和 `cp::seq` 函数。例如 `#include "generic/seq-dp.hpp"` 即可使用 `a.lis()`。[统一入口](sequence.hpp)

1. **构造与变换**。用 `auto a=cp::Sequence<int>::read(n)` 读入。显式调用 `read_1based(n)` 返回带占位元素的普通 vector。`prefix_sum`、`suffix_sum` 长度均为 n+1，`diff()[0]` 是原首项。`compress` 返回秩和升序字典，`arg_sort` 对相等值保留原顺序。另有 `print`、`unique_sorted`、`run_length_encode`、原地 `rotate_left/right`。64 位整数的默认累加类型为 `__int128`；可以显式写 `prefix_sum<long long>()`。[构造与基础算法](../basic/sequence.hpp)
2. **判定与统计**。`is_sorted`、`is_strictly_increasing`、`is_palindrome`、`is_permutation(off=1)`、`inversions`、`mex`、`count_distinct`、`freq_map`。`mode` 并列时取较小值；`majority_element` 验证出现次数严格超过一半，两者均可返回空 optional。[基础统计](../basic/sequence.hpp)
3. **栈与窗口**。`prev_smaller`、`next_smaller`、`prev_greater`、`next_greater` 无解为 -1，`strict=false` 接受等值。`sliding_min/max(k)` 要求 k>0。`max_subarray_sum()` 返回可选的 `{sum,l,r}`，两端均含，空输入无解；`largest_rectangle()` 用于非负柱高。[栈与窗口](../basic/sequence.hpp)
4. **子序列与偏序**。`lis/lds(strict)` 返回长度、下标和值。`lcs(other)` 还给出两侧的下标。`edit_distance(b)` 支持插入、删除、替换。只关心编辑距离是否至多 k 时用 `edit_distance(b,k)`，超限返回 k+1。`cartesian_tree(is_min)` 返回根、父亲和左右儿子。`build_cdq_pairs()` 接受三元组，对每个点统计三维均不大于它的其他点，重合点按不同下标互计。[经典 DP 与 CDQ](seq-dp.hpp)
5. **区间索引**。`build_st(op)`、`build_fenwick()`、`build_range_fenwick()`、`build_segtree(op,e)` 和 `build_lazy_segtree<Info,Tag>()` 复用泛型区间结构。主席树支持 `kth(l,r,k)`、`distinct(l,r)`；小波矩阵另提供 `rank(l,r,x)` 和严格前驱后继。k 从 0 开始。普通莫队调用 `mo_query(queries,add,remove,report)`，带修版本在 queries 前传入点赋值列表，询问 `{l,r,t}` 使用前 t 次修改后的状态。[区间索引与莫队](seq-range.hpp)
6. **排列**。`inv_perm`、`compose`、`perm_cycles`、`perm_pow`、`perm_sign` 默认对 0..n-1 操作，可传 off=1。`cantor_rank` 和 `cantor_unrank` 是互逆的升序 0-based 排名；要求通常意义的“第 k 大”可用 `cantor_unrank_largest(n,k)`，k 从 1 起。精确排名支持 n≤20。[置换](seq-permutation.hpp)
7. **字符串与匹配**。`min_period`、`kmp_pi`、`kmp_find(pattern)`、`z_func`、`manacher`、`rolling_hash`、`suffix_array`、`build_sam`、`build_pam`、`build_ac_automaton(patterns)`、`min_rotation`、`lyndon_factorization`。双模哈希 O(1) 取子串哈希，二分 LCP 为 O(log n)；同一串的精确 LCP 可从后缀数组建立 RMQ 索引。`min_rotation` 给起点，Lyndon 分解给闭区间。[字符串](seq-string.hpp)
8. **多项式**。`fft_mul` 用浮点运算，`ntt_mul(other,mod)` 给模卷积。`fwt_or/and/xor(other)` 给两序列的位运算卷积。系数按升幂排列，`poly_inv/ln/exp(n)`、`poly_pow(k,n)` 保留前 n 项，`poly_div_mod` 返回商与余式。`berlekamp_massey` 在质数模下推递推；`linear_recurrence_kth(coeff,k,mod)` 已知系数时直接用 Bostan–Mori，省略 coeff 时先做 BM。模数缺省为 998244353。[多项式](seq-poly.hpp)
9. **位运算**。`xor_basis()` 支持 `contains`、`max_xor`、`kth`，第 0 小是空集产生的 0。`max_xor_pair()` 选两个不同下标；`sos_dp()` 求子集和，`inverse_sos()` 做子集反演，`subset_convolution(other)` 求不交子集卷积。集合数组的长度为 2 的幂。[线性基与子集运算](seq-bit.hpp)
