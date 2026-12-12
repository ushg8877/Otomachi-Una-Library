# Otomachi Una Library

Otomachi Una 的 XCPC 算法模板库。使用 GNU C++17 或更新标准。

## 如何使用

以 [basic/template.cpp](basic/template.cpp) 为底稿，在 `main` 前加入需要的算法。标准库由底稿统一引入。新写的 `cp` 模块、`Graph` 和 `Tree` 从 0 编号，读边默认减去 `off=1`。旧版单项模板保留原下标，特别是 `setN(n)` 常表示 1 到 n。区间端点以各模板的接口注释为准。

- **按需拼成单文件**。在库根目录运行下面的命令，[assemble.py](tools/assemble.py) 会按依赖顺序插入所选片段、去重并写入新文件。省略 `-o` 时输出到标准输出。需要 Python 3。生成的 C++ 文件可以单独复制到评测机。
- **直接粘贴**。按文件注释先放依赖，再放算法。例如 `string/runs.cpp` 需要依次放入 `data-structure/linear-rmq.cpp` 和 `string/suffix-array.cpp`。同名的 `mint`、`poly`、`segt` 实现各选一份。
- **在本地包含**。用 `#include "generic/seq-dp.hpp"` 即可调用 `cp::Sequence<int> a{3,1,2}; auto s=a.lis();`。只用基础操作时用 [basic/sequence.hpp](basic/sequence.hpp)，需要全部扩展时用 [generic/sequence.hpp](generic/sequence.hpp)。[泛型接口速查](generic/README.md) · [可运行示例](generic/examples.cpp)

```powershell
python tools/assemble.py tree/tree-basic.cpp generic/seq-dp.hpp -o solve.cpp
g++ -std=gnu++17 -O2 solve.cpp -o solve.exe
```

[gen/gen.cpp](gen/gen.cpp) 和 [generic/examples.cpp](generic/examples.cpp) 自带 `main`，分别独立编译。使用 `basic/fast-io.cpp` 时，用 `input` 和 `output` 完成读写，同一条流只用一套缓冲。

- [使用手册](manual/manual.pdf)：接口、调用顺序、例子和限制；源码为 [manual.tex](manual/manual.tex)。根目录 `manual.pdf` 是同一份文件。
- [XCPC 考场手册](manual/icpc-handbook.pdf)：旧版速查，当前接口以源码为准。
- [路径迁移记录](PATHS.md)：旧路径与新路径对应关系，结构体及函数名尽量保留。

`manual/icpc/code` 是旧手册的历史代码快照。`manual/tools/build_icpc_handbook.py` 可从当前模板生成另一本 `generated-handbook.tex`，不会覆盖考场手册，也不会自动替换成简化算法。使用手册在 manual 目录运行 XeLaTeX 三次即可重建。

## 模板目录

### 基础

- [basic/template.cpp](basic/template.cpp)　`first_true` 和 `last_true` 在整数闭区间上二分，返回 `optional`，支持跨越 64 位有符号数的完整值域。
- [basic/DSU.cpp](basic/DSU.cpp)　旧路径，接口与 [disjoint-set.cpp](data-structure/disjoint-set.cpp) 相同。
- [basic/gcc-fast.cpp](basic/gcc-fast.cpp) · [优化选项示例](basic/gcc-optimize.cpp) · [QOJ 专用片段](basic/gcc-qoj.cpp)　按目标 CPU、编译器与浮点要求选用。
- [basic/sequence.hpp](basic/sequence.hpp)　单文件 `Sequence<T>`，读写、增删、排序、前后缀和、离散化、频次统计、单调栈和滑窗。
- [basic/debug.cpp](basic/debug.cpp)　用 `-DLOCAL` 开启 `dbg(a,b,...)`，支持嵌套 STL 容器、元组与队列。提交时参数不求值。
- [basic/coordinate-compression.cpp](basic/coordinate-compression.cpp)
- [basic/fast-io.cpp](basic/fast-io.cpp)
- [basic/vector.cpp](basic/vector.cpp)

### 基本算法

- [algorithm/state-search.cpp](algorithm/state-search.cpp)　给出后继函数即可打表。`state_bfs(s,next)` 返回步数与前驱，`path_to(t)` 还原方案；`state_reachable` 枚举可达状态。`sg_solver` 支持无环博弈，能查询必胜态和获胜着法。显式给出博弈图时也可以用 [SG_Game](math/sprague-grundy.cpp)。
- [algorithm/enumeration.cpp](algorithm/enumeration.cpp)　`enum_partitions(n)` 枚举整数划分，`enum_subsets(mask)` 枚举子集，`enum_k_subsets(n,k,visit)` 枚举固定大小的子集。
- [algorithm/enumerate-trees.cpp](algorithm/enumerate-trees.cpp)　`enum_trees(n,visit)` 通过 Prüfer 序列枚举标号树，先粘贴 [Tree](tree/tree-basic.cpp)。划分、子集和标号树均可逐个回调，节省空间。
- [algorithm/grid.cpp](algorithm/grid.cpp)　`Grid<char>` 和 `Grid<int>` 均可读入、旋转、翻转和网格 BFS。`bfs_if(sources,passable,8)` 支持自定义通行条件，`bfs01(start,cost)` 接受 0/1 边权，负数表示禁行。前缀和用 `g.prefix_sum_2d().query_rect(...)`；矩形加先取 `auto d=g.diff_2d()`，多次 `add_rect` 后用 `d.values()` 还原。矩形为左闭右开。
- [algorithm/lis.cpp](algorithm/lis.cpp)　最长严格上升子序列长度 `LIS(a)`，最长不降用 `LIS(a,false)`
- [algorithm/lcs.cpp](algorithm/lcs.cpp)　最长公共子序列长度 `LCS(a,b)`，支持两个 vector 或两个 string
- [algorithm/inversion-count.cpp](algorithm/inversion-count.cpp)　逆序对数 `inv_count(a)`，返回 ll
- [algorithm/window-min-max.cpp](algorithm/window-min-max.cpp)　长为 k 的每个窗口的最小值、最大值 `window_min(a,k)`、`window_max(a,k)`
- [algorithm/max-subarray.cpp](algorithm/max-subarray.cpp)　非空连续子段的最大和 `max_subarray(a)`，要求 a 非空
- [algorithm/merge-intervals.cpp](algorithm/merge-intervals.cpp)　闭区间求并 `merge_intervals(a)`，返回排好序的不相交区间

### 数据生成

`rnd.choice(a)` 随机取一个值，`rnd.array(n,make)` 逐个调用 `make(i)`。需要约束树形时用 `gen_parent_tree(n,parent,relabel)`，传入的 `parent(v)` 返回 1 到 v−1 的父亲编号。

整数、实数、排列和字符串分别用 `rnd(l,r)`、`rnd.real(l,r)`、`gen_perm` 和 `gen_string`。树形可选 `gen_tree`、`gen_chain`、`gen_star`、`gen_caterpillar(n,spine)`。`gen_graph(n,m)` 默认连通，`gen_dag(n,m,true)` 生成弱连通 DAG。

直接复制 [gen/gen.cpp](gen/gen.cpp) 即可编译运行。改文件末尾的 `generate()` 就能换成题目的输入格式。默认输出一棵随机带权树，首行为点数 `n`，接下来 `n-1` 行各有一条边 `u v w`。

```powershell
g++ -std=gnu++17 -O2 gen/gen.cpp -o gen.exe
.\gen.exe 42
```

可省略种子以使用时钟初始化。已有程序可继续包含 [gen/gen.h](gen/gen.h)，复制这个兼容头时，请将 `gen.cpp` 放在它旁边。
`rnd()` 返回 64 位无符号随机数，`rnd(l,r)` 在闭区间内均匀取整数，`rnd.set(seed)` 固定种子。
`gen_tree(n)` 返回点编号为 1 到 n 的随机树边集。

### 数据结构

- [data-structure/offline-connectivity.cpp](data-structure/offline-connectivity.cpp)　可回滚并查集与离线动态连通性。按时间依次调用 `add`、`remove`、`query`，最后 `solve()` 按询问顺序返回答案。
- [generic/group-range.hpp](generic/group-range.hpp)　`RangeFenwick<T>` 支持闭区间加和区间求和。可用 `a.build_range_fenwick()` 从序列线性建表。
- [generic/fold-queue.hpp](generic/fold-queue.hpp)　双栈维护非交换的队列聚合，适用于滑动窗口矩阵乘积。
- [data-structure/deque.cpp](data-structure/deque.cpp)　可扩容的循环双端队列。
- [data-structure/dynamic-order-statistics.cpp](data-structure/dynamic-order-statistics.cpp)　`OrderStatistics` 维护可重整数集合。支持插入、删除一个元素、查第 k 小、前 k 大之和、下中位数和到中位数的绝对偏差和。每次查询可传不同的 k。
- [data-structure/bitset.cpp](data-structure/bitset.cpp)
- [data-structure/disjoint-set-rollback.cpp](data-structure/disjoint-set-rollback.cpp)
- [data-structure/disjoint-set.cpp](data-structure/disjoint-set.cpp)
- [data-structure/fast-set.cpp](data-structure/fast-set.cpp)
- [data-structure/fenwick/fenwick.cpp](data-structure/fenwick/fenwick.cpp)
- [data-structure/fenwick/max.cpp](data-structure/fenwick/max.cpp)
- [data-structure/fenwick/min.cpp](data-structure/fenwick/min.cpp)
- [data-structure/fenwick/sum.cpp](data-structure/fenwick/sum.cpp)
- [data-structure/fhq-treap.cpp](data-structure/fhq-treap.cpp)　每棵树独立维护随机引擎，调试时可用 `f.seed(42)` 固定种子。
- [data-structure/li-chao-tree.cpp](data-structure/li-chao-tree.cpp)
- [data-structure/li-chao-tree-static.cpp](data-structure/li-chao-tree-static.cpp)
- [data-structure/linear-rmq.cpp](data-structure/linear-rmq.cpp)
- [data-structure/ordered-disjoint-interval-tree-fast.cpp](data-structure/ordered-disjoint-interval-tree-fast.cpp)
- [data-structure/ordered-disjoint-interval-tree.cpp](data-structure/ordered-disjoint-interval-tree.cpp)　两版 ODT 的 `extract` 只读，需保留分裂点时显式调用 `split`。　整数闭区间 ODT。assign 返回被覆盖的旧区间，split/get 用于分裂和单点查询，union_length 返回当前被覆盖的整数点数。
- [data-structure/priority-queue-two-stacks.cpp](data-structure/priority-queue-two-stacks.cpp)
- [data-structure/rollback-int.cpp](data-structure/rollback-int.cpp)
- [data-structure/rollback-int64.cpp](data-structure/rollback-int64.cpp)
- [data-structure/segment-tree/dynamic.cpp](data-structure/segment-tree/dynamic.cpp)
- [data-structure/segment-tree/iterative-prefix.cpp](data-structure/segment-tree/iterative-prefix.cpp)
- [data-structure/segment-tree/lazy.cpp](data-structure/segment-tree/lazy.cpp)
- [data-structure/segment-tree/merge.cpp](data-structure/segment-tree/merge.cpp)
- [data-structure/segment-tree/point.cpp](data-structure/segment-tree/point.cpp)
- [data-structure/segment-tree/range-add-max.cpp](data-structure/segment-tree/range-add-max.cpp)
- [data-structure/segment-tree/range-add-min.cpp](data-structure/segment-tree/range-add-min.cpp)
- [data-structure/segment-tree/range-add-sum.cpp](data-structure/segment-tree/range-add-sum.cpp)
- [data-structure/sparse-table.cpp](data-structure/sparse-table.cpp)

### 图论

- [graph/graph-basic.cpp](graph/graph-basic.cpp)　`Graph<> g(n)` 建无向图，`Graph<true> g(n)` 建有向图。`g.read_wedge(m)` 默认读入 1-based 端点，后续查询用 0-based 点号。涵盖连通性、最短路、生成树、欧拉路、网络流、匹配和特殊图。常用接口索引在源码开头。
- [graph/01-bfs.cpp](graph/01-bfs.cpp)
- [graph/bfs.cpp](graph/bfs.cpp)
- [graph/block-cut-tree.cpp](graph/block-cut-tree.cpp)
- [graph/chordal.cpp](graph/chordal.cpp)
- [graph/dijkstra.cpp](graph/dijkstra.cpp)
- [graph/directed-mst.cpp](graph/directed-mst.cpp)
- [graph/edge-biconnected.cpp](graph/edge-biconnected.cpp)
- [graph/flow/dinic.cpp](graph/flow/dinic.cpp)　`Dinic<long long> f(n)` 非递归阻塞流，`flow(s,t,limit)` 返回新增流量。跑满后 `min_cut(s)` 取源侧，`reset_flow()` 恢复初始容量。
- [graph/flow/max-flow-hlpp.cpp](graph/flow/max-flow-hlpp.cpp)
- [graph/flow/min-cost-flow-isap.cpp](graph/flow/min-cost-flow-isap.cpp)
- [graph/flow/min-cost-flow-simplex.cpp](graph/flow/min-cost-flow-simplex.cpp)
- [graph/matching/bipartite.cpp](graph/matching/bipartite.cpp)
- [graph/matching/general.cpp](graph/matching/general.cpp)
- [graph/matching/regular-bipartite.cpp](graph/matching/regular-bipartite.cpp)
- [graph/shortest-path-label.cpp](graph/shortest-path-label.cpp)
- [graph/steiner-tree.cpp](graph/steiner-tree.cpp)
- [graph/two-sat.cpp](graph/two-sat.cpp)

### 树

- [tree/tree-basic.cpp](tree/tree-basic.cpp)　`Tree t(n); t.read_edge(n-1); t.hld_init(0);` 后可直接调用 `lca`、`dist`、`jump`，或用 `get_path_segments` 按路径方向拆成 DFS 序闭区间。换根查询使用 `rooted_lca(u,v,rt)` 和 `rooted_size(u,rt)`，泛型换根 DP 用 `rerooting<Info>(finish,lift)`。另含直径、重心、长链剖分、虚树、点分治、树上启发式合并、树哈希和 Prüfer 编解码。
- [tree/centroid-tree.cpp](tree/centroid-tree.cpp)　点分树。
- [tree/long-chain-decomposition.cpp](tree/long-chain-decomposition.cpp)　长链剖分。
- [tree/virtual-tree.cpp](tree/virtual-tree.cpp)　从关键点构建虚树，可传入兼容的树剖布局。
- [tree/cartesian-tree.cpp](tree/cartesian-tree.cpp)
- [tree/centroid-decomposition.cpp](tree/centroid-decomposition.cpp)
- [tree/divide-combine-tree.cpp](tree/divide-combine-tree.cpp)
- [tree/heavy-light-decomposition.cpp](tree/heavy-light-decomposition.cpp)

### 字符串

`AC`、`SAM`、`GSAM`、`PAM` 默认处理带前导空格的小写字符串。连续字符集可写成 `DenseAC<10,'0'>` 或 `DenseSAM<256,0>`。大字符集也可以使用 [稀疏自动机](generic/seq-string.hpp)。`border(s,0)`、`z_function(s,0)`、`Manacher::build(s,0)` 支持普通 0-based 串。

- [string/aho-corasick.cpp](string/aho-corasick.cpp)
- [string/generalized-suffix-automaton.cpp](string/generalized-suffix-automaton.cpp)
- [string/kmp-z.cpp](string/kmp-z.cpp)
- [string/lyndon.cpp](string/lyndon.cpp)
- [string/manacher.cpp](string/manacher.cpp)
- [string/palindromic-automaton.cpp](string/palindromic-automaton.cpp)
- [string/rolling-hash.cpp](string/rolling-hash.cpp)
- [string/runs.cpp](string/runs.cpp)
- [string/suffix-array.cpp](string/suffix-array.cpp)
- [string/suffix-automaton.cpp](string/suffix-automaton.cpp)

### 数学

- [math/big-decimal.cpp](math/big-decimal.cpp)　定点高精度小数，依赖高精度整数。
- [math/lucas.cpp](math/lucas.cpp)　小质数模用 `lucas(n,k,p)`。多次查询用 `Lucas cb(7); cb.C(23,7);`，结果为 3。建表时间和空间均为 O(p)，每次查询 O(logₚ n)。
- [math/composite-binomial.cpp](math/composite-binomial.cpp)　扩展 Lucas 用 `exlucas(n,k,m)`，支持任意正 `int` 模数。多次查询用 `ExLucas cb(72); cb.C(23,7);`，结果为 69。保留原名 `CompositeBinomial`。默认只为不超过 200 万的质数幂建表，可用第二个构造参数调整上限。单次函数和超出上限的部分直接连乘，若 k 和 n−k 都很大，优先为各质数幂建表。
- [math/sequence-inference.cpp](math/sequence-inference.cpp)　`reconstruct_rational(x,m)` 重构界内的最简分数；`berlekamp_massey(a)` 猜线性递推；`lagrange_interp(x,y,k)` 算第 k 处的插值。若横坐标是 0 到 n−1，可用 `lagrange_consecutive(y,k)` 线性求值。递推和插值可配合质数模的 [ModInt](math/mod-int.cpp)。
- [math/comb.cpp](math/comb.cpp)　先粘贴 [ModInt](math/mod-int.cpp)。`Comb<> cb` 提供 `cb.C(n,k)`、`P`、`H`、`Lucas`、`Catalan`、`Stirling1`（无符号）和 `Stirling2`。小质数模可写 `Comb<ModInt<7>> cb`；旧底稿的全局 `C(k,n)` 参数顺序相反。
- [math/matrix.cpp](math/matrix.cpp)　矩阵乘法、幂、任意正模数下的行列式。矩阵秩与逆配合 [Gauss](math/gaussian-elimination.cpp)；实数与质数域方程组分别用 `Gauss<double>`、`Gauss<mint>`，异或方程组用 [Xor_Gauss](math/xor-equations.cpp)。
- [math/simplex.cpp](math/simplex.cpp)　`Simplex::solve(A,b,c)` 在 `Ax≤b, x≥0` 下最大化目标值，返回状态、最优值和一组最优解。
- [math/big-int.cpp](math/big-int.cpp)
- [math/dynamic-mod-int.cpp](math/dynamic-mod-int.cpp)
- [math/gaussian-elimination.cpp](math/gaussian-elimination.cpp)
- [math/linear-basis/field-prefix.cpp](math/linear-basis/field-prefix.cpp)
- [math/linear-basis/field.cpp](math/linear-basis/field.cpp)
- [math/linear-basis/xor-prefix.cpp](math/linear-basis/xor-prefix.cpp)
- [math/linear-basis/xor.cpp](math/linear-basis/xor.cpp)
- [math/mod-int.cpp](math/mod-int.cpp)
- [math/montgomery.cpp](math/montgomery.cpp)
- [math/partisan-game.cpp](math/partisan-game.cpp)
- [math/rational.cpp](math/rational.cpp)
- [math/sprague-grundy.cpp](math/sprague-grundy.cpp)
- [math/xor-equations.cpp](math/xor-equations.cpp)

### 数论

- [number-theory/segmented-sieve.cpp](number-theory/segmented-sieve.cpp)　分段枚举闭区间内的质数，可逐项回调。
- [number-theory/divisor-transform.cpp](number-theory/divisor-transform.cpp)　约数与倍数变换、GCD 和 LCM 卷积。下标 0 占位。
- [number-theory/prime-count.cpp](number-theory/prime-count.cpp)　`Prime_Count` 在 `setN(n)` 后查询整除分块端点的质数个数。
- [number-theory/congruences.cpp](number-theory/congruences.cpp)　扩展欧几里得、CRT / exCRT、最小非负离散对数 BSGS / exBSGS。先粘贴 [modular-arithmetic.cpp](number-theory/modular-arithmetic.cpp)。
- [number-theory/modular-roots.cpp](number-theory/modular-roots.cpp)　最小原根和 Cipolla 模平方根。先粘贴 [pollard-rho.cpp](number-theory/pollard-rho.cpp)，其中 `is_prime`、`factor`、`divisors` 支持无符号 64 位整数（分解与求约数要求正整数）。
- [number-theory/min25-sieve.cpp](number-theory/min25-sieve.cpp)　通用 `min25_sum`，传入质数处的函数分解和质数幂处的取值；文件开头给出欧拉函数前缀和示例。
- [number-theory/dujiao-sieve.cpp](number-theory/dujiao-sieve.cpp)
- [number-theory/floor-sum.cpp](number-theory/floor-sum.cpp)　`floor_sum(n,m,a,b)` 对 i=0 到 n−1 求和，`floor_sum(l,r,a,b,m)` 对非负闭区间求和。a、b 可为负数，结果为 `__int128`。
- [number-theory/linear-sieve.cpp](number-theory/linear-sieve.cpp)　`LinearSieve s(n)` 线性筛出 prime[1..m]、最小质因子 minp、欧拉函数 phi 与莫比乌斯函数 mu。与 Pollard-Rho 或 ModInt 组合时，可先定义 `LINEAR_SIEVE_NO_GLOBALS`，仅使用类接口。
- [number-theory/modular-arithmetic.cpp](number-theory/modular-arithmetic.cpp)
- [number-theory/pollard-rho.cpp](number-theory/pollard-rho.cpp)
- [number-theory/stern-brocot.cpp](number-theory/stern-brocot.cpp)

### 多项式

基础版与完整版任选一份。手动粘贴带 `-fast` 的版本时需在底稿加 `#include <immintrin.h>` 并确认目标支持所需指令集。拼接工具会为这些版本引入该头。

- [polynomial/fwt.cpp](polynomial/fwt.cpp)
- [polynomial/int64.cpp](polynomial/int64.cpp)
- [polynomial/mtt-fast.cpp](polynomial/mtt-fast.cpp)（基础版）
- [polynomial/mtt-fast-full.cpp](polynomial/mtt-fast-full.cpp)（完整版）
- [polynomial/mtt.cpp](polynomial/mtt.cpp)（基础版）
- [polynomial/mtt-full.cpp](polynomial/mtt-full.cpp)（完整版）
- [polynomial/ntt-fast.cpp](polynomial/ntt-fast.cpp)（基础版）
- [polynomial/ntt-fast-full.cpp](polynomial/ntt-fast-full.cpp)（完整版）
- [polynomial/ntt.cpp](polynomial/ntt.cpp)（基础版）
- [polynomial/ntt-full.cpp](polynomial/ntt-full.cpp)（完整版）

### 计算几何

- [geometry/closest-pair.cpp](geometry/closest-pair.cpp)　`closest_pair(points)` 在 O(n log n) 时间内返回原数组的最近点对下标。
- [geometry/polygon.cpp](geometry/polygon.cpp)　向量旋转、线段距离与交点、中垂线、多边形有向面积与周长、点在简单多边形内判定。严格凸包可用 `locate_convex(q)` 在 O(log n) 时间内定位。点与向量沿用 [Point](geometry/point.cpp)，极角排序用 [cmp](geometry/basic.cpp)。
- [geometry/calipers.cpp](geometry/calipers.cpp)　把 [convex](geometry/convex-hull.cpp) 的结果传给 `hull_diameter` 或 `min_area_rectangle`，线性求凸包直径端点或最小面积外接矩形。半平面交沿用 [half_plane_intersection](geometry/half-plane.cpp)。
- [geometry/circle.cpp](geometry/circle.cpp)　圆与直线或圆的交点、相交面积、切线、随机增量最小覆盖圆。依赖与粘贴顺序见文件首行。
- [geometry/point.cpp](geometry/point.cpp)
- [geometry/basic.cpp](geometry/basic.cpp)
- [geometry/convex-hull.cpp](geometry/convex-hull.cpp)
- [geometry/convex-extreme.cpp](geometry/convex-extreme.cpp)
- [geometry/triangle-center.cpp](geometry/triangle-center.cpp)
- [geometry/line.cpp](geometry/line.cpp)
- [geometry/half-plane.cpp](geometry/half-plane.cpp)

辅助工具：[交互测试器](basic/interact.py)。
