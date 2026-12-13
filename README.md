# Otomachi Una Library

Otomachi Una 的 XCPC 算法模板库。面向 Linux x86-64，使用 GNU C++17 或 GNU C++20。

## Linux 与 Sublime Text

直接复制 [template.cpp](basic/template.cpp) 到解题文件即可。用 Sublime Text 4 时还可以从仓库根目录运行下面的命令，生成含全部片段和 [Linux 构建配置](tools/sublime/Otomachi%20Linux.sublime-build) 的安装包。

```bash
python3 tools/build-sublime.py
```

把 `Otomachi.sublime-package` 放进 Sublime Text 的 `Installed Packages`。普通 Linux 安装通常在 `$HOME/.config/sublime-text/Installed Packages/`。也可以用菜单 `Preferences → Browse Packages…` 打开 `Packages`，返回上一级即可找到 `Installed Packages`。更新时只替换这个包。若以前手写过同名触发词的片段，请确认选中的是新包。

1. 保存一个 `.cpp` 文件，确认语法为 C++。在空文件输入 `una` 后按 Tab，光标会停在 `main` 里。
2. 在 `main` 前面的空行输入 `una_graph_paths_dijkstra` 或 `una_data_structure_hash_map` 后按 Tab。触发词通常是 `una_` 加去掉扩展名的路径，将目录分隔符和连字符换成下划线。输入前缀即可从候选中选择。
3. 按 Ctrl+Shift+B 选 `Otomachi Linux`，之后 Ctrl+B 沿用这套配置。默认用 `g++ -std=gnu++17 -O2` 编译当前解题文件，输出 `文件名.cpp.bin`。也有编译并运行、调试并运行、GNU++20 三个选项。调试打开 `DEBUG`，保留标准输入输出。`LOCAL` 专用于本地文件重定向。

若把源码写进自定义片段，Sublime 会解释反斜杠和光标标记。包生成器会统一保护这些字符和 XML 特殊字符。独立算法只需插入底稿，编译时选择完整的解题文件。`python3 tools/check-linux.py` 可以逐份检查、测试整库混贴和调试输出。

## 选模板

把所需文件整份粘到 [basic/template.cpp](basic/template.cpp) 的 `main` 前就能用。依赖已经内嵌，公共代码有独立的防重宏，同一份代码里可以混贴多种算法。

从对应目录的 `basic.hpp` 看结构体。常用操作直接写在类里，其余方法只声明，每组声明上方标了实现文件。图、树、字符串、序列和几何的 `all.hpp` 会引入本类的全部扩展。旧路径请查[迁移表](PATHS.md)。

| 分类 | 基础结构体 | 按题目选择实现 |
| --- | --- | --- |
| [图](graph/basic.hpp) | `Graph<Directed>`，建图、读边、BFS、DFS、弱连通分量 | [Dijkstra](graph/paths/dijkstra.hpp) · [强连通](graph/connectivity/scc.hpp) · [生成树](graph/mst/forest.hpp) · [最大流](graph/flow/max-flow.hpp) · [费用流](graph/flow/cost-flow.hpp) · [带花树](graph/matching/blossom.hpp) |
| [树](tree/basic.hpp) | `Tree`，树剖、LCA、路径、直径、重心 | [虚树](tree/virtual.hpp) · [换根 DP](tree/reroot.hpp) · [分解和启发式合并](tree/decompose.hpp) · [哈希与 Prüfer](tree/code.hpp) |
| [字符串](string/basic.hpp) | `cp::String`，读写、访问、回文判定 | [KMP 与 Z](string/kmp.hpp) · [Manacher](string/manacher.hpp) · [哈希](string/hash.hpp) · [后缀数组](string/suffix.hpp) · [最小表示](string/lyndon.hpp) · [SAM](string/automaton/sam.hpp) · [PAM](string/automaton/pam.hpp) · [AC](string/automaton/ac.hpp) |
| [序列](sequence/basic.hpp) | `cp::Sequence<T>`，排序、差分、前后缀、离散化 | [统计](sequence/stats.hpp) · [单调栈和滑窗](sequence/window.hpp) · [子序列](sequence/dp.hpp) · [区间查询](sequence/range.hpp) · [置换](sequence/permutation.hpp) · [位运算](sequence/bit.hpp) |
| [网格](algorithm/basic.hpp) | `Grid<T>`，读入、旋转、翻转、邻居 | [二维前缀和与差分](algorithm/grid-prefix.hpp) · [搜索](algorithm/grid-bfs.hpp) |
| [数据结构](data-structure/basic.hpp) | `DSU`，点号默认从 1 开始 | [枚举连通块](data-structure/disjoint-set.cpp) · [泛型并查集](generic/dsu.hpp) · [线段树](generic/range.hpp) |
| [组合数学](math/basic.hpp) | `ModInt<P>` 和 `Comb<Mint>`，排列与组合 | [Lucas 与卡特兰数](math/comb-lucas.hpp) · [斯特林数](math/stirling.hpp) · [合数模组合数](math/composite-binomial.cpp) |
| [数论](number-theory/basic.hpp) | `NumberTheory`，最大公约数、快速幂、扩展欧几里得 | [同余方程](number-theory/congruences.cpp) · [分解质因数](number-theory/pollard-rho.cpp) · [原根和模平方根](number-theory/modular-roots.cpp) |
| [多项式](polynomial/basic.hpp) | `cp::Polynomial<T>`，系数、求值、求导、加减 | [FFT](polynomial/fft.hpp) · [NTT](polynomial/ntt.hpp) · [FWT](polynomial/fwt.hpp) · [形式幂级数](polynomial/fps.hpp) · [BM](polynomial/bm.hpp) · [递推](polynomial/recurrence.hpp) |
| [几何](geometry/basic.hpp) | `Point<T>`、`Vec<T>`、`PointSet<T>` | [极角排序](geometry/arg-sort.hpp) · [凸包](geometry/convex-hull.cpp) · [旋转卡壳](geometry/calipers.cpp) · [圆](geometry/circle.cpp) |
| [代数](generic/basic.hpp) | `cp::AddGroup<T>`、`cp::XorGroup<T>` | [模群和置换群](generic/groups.hpp) · [幺半群](generic/monoid.hpp) · [半环](generic/semiring.hpp) |
| [数据生成](gen/basic.hpp) | `Random`，可直接调用 `rnd(l,r)` | [可运行的生成器](gen/gen.cpp) |
| [基础工具](basic/basic.hpp) | `compress<T,0>`，原地离散化 | [比赛底稿](basic/template.cpp) · [快读快写](basic/fast-io.cpp) · [完整调试输出](basic/debug.cpp) |

## 怎么选下标

每份模板单独设置起点。同一道题里，可以用 1 到 n 的点号，同时用从 0 开始的字符串和多项式。

| 模板 | 默认 | 切换写法 |
| --- | --- | --- |
| 图、树 | 1 | `Graph<true,0> g(n)`、`Tree t(n,0)` |
| 传统并查集、树剖及多数单项图模板 | 1 | `dsu.setN(n,0)`。支持任意左右端点的模板仍可用 `setRange(l,r)` |
| 生成器的图、树、排列 | 1 | `gen_permutation(n,0)`，图和树的生成函数末尾传 0 |
| 序列、字符串、网格、点集 | 0 | `cp::Sequence<int,1> a{3,1,2}`、`cp::String s("aba",1)`、`Grid<int,1> g(h,w)`、`PointSet<int> p(points,1)` |
| 泛型区间结构、树上路径 | 0 | `cp::Fenwick<int,1>`、`cp::SegTree<int,plus<int>,1>`、`cp::HLD<Info,1>` |
| 多项式 | 0 | `cp::Polynomial<int,1>` 可以改变访问位置。`coeff(i)` 始终取第 i 次项 |

- 图和树的 `read_edge(m,off)` 可单独指定输入编号，默认跟随对象。`g[u]` 遍历邻边，`g.edge(id)` 查边，`d[u]` 查距离。`g.adj` 和 `g.edges` 是从 0 开始的底层存储。给泛型最短路传图时可写 `cp::dijkstra<cp::AdditiveDist<ll>>(g,s,g.base)`。
- `Sequence` 和 `String` 接收原数组或原串，不需要占位符。返回的向量紧凑存放，其中的位置随起点变化。序列建出的区间结构继承起点，`kth(l,r,k)` 的三个参数也跟随它。前缀长度、位号、幂次等仍用数学定义。
- 树与网格按点或坐标访问的数组保留占位。`TreeLayoutBase<1>` 接收紧凑的 n 项父亲表，从 `Tree t(n)` 转换时传 `vector<int>(t.parent.begin()+1,t.parent.end())`。区间查询通常为闭区间，网格矩形为左闭右开。
- 单项模板保留原有惯例，如 `Dinic<ll> f(n,1)` 显式选 1，默认用 0。旧版字符串自动机默认带前导占位，传 `off=0` 可用原串。具体重载见各文件注释。

## 直接粘贴

例如把 [后缀数组](string/suffix.hpp) 和 [最长上升子序列](sequence/dp.hpp) 整份粘在 `main` 前。已经贴过基础类也可以直接追加。

```cpp
cp::String s("banana");
auto sa=s.suffix_array(); // sa.sa 为 {5,3,1,0,4,2}
cp::Sequence<int,1> a{3,1,2};
auto sub=a.lis(); // sub.indices 为 {2,3}
```

同名实现可以共存。混用时显式写 `ntt::poly`、`ntt_fast::poly`、`static_mod::mint` 或 `dynamic_mod::mint` 等限定名。旧短名优先指向先粘贴的版本。[泛型接口速查](generic/README.md) · [可运行示例](generic/examples.cpp)

## 可选的拼接工具

[assemble.py](tools/assemble.py) 可以自动去重和裁掉未选算法的声明。`--keep-interfaces` 保留接口，`--fragment` 只输出片段，`--after` 跳过已经贴过的部分。维护公共代码时，在原文件的同名宏段中修改，运行 `python3 tools/assemble.py --sync` 更新副本，`--check` 检查一致性。

```bash
python3 tools/assemble.py tree/basic.hpp sequence/dp.hpp -o solve.cpp
g++ -std=gnu++17 -O2 solve.cpp -o solve
```

[gen/gen.cpp](gen/gen.cpp) 和 [generic/examples.cpp](generic/examples.cpp) 自带 `main`，分别独立编译。使用 `basic/fast-io.cpp` 时，用 `input` 和 `output` 完成读写，同一条流只用一套缓冲。

- [使用手册](manual/manual.pdf)：接口、调用顺序、例子和限制；源码为 [manual.tex](manual/manual.tex)。根目录 `manual.pdf` 是同一份文件。
- [XCPC 考场手册](manual/icpc-handbook.pdf)：旧版速查，当前接口以源码为准。
- [路径迁移记录](PATHS.md)：旧路径与新路径对应关系，结构体及函数名尽量保留。

`manual/icpc/code` 是旧手册的历史代码快照。`manual/tools/build_icpc_handbook.py` 可从当前模板生成另一本 `generated-handbook.tex`，不会覆盖考场手册，也不会自动替换成简化算法。使用手册在 manual 目录运行 XeLaTeX 三次即可重建。

## 调试和性能测试

在 [template.cpp](basic/template.cpp) 里直接写 `debug(dq,pq)`。用 `-DDEBUG` 打开 `cerr`、`debug`、`debugl` 和 `dbg`，可以同时打印任意多个表达式。只开 `-DLOCAL` 时，`dbg` 仍可用，输入和输出会重定向到 `Otomachi_Una.in` 和 `Otomachi_Una.out`。重定向写在 `assert(freopen(...))` 中，本地读写文件时不要同时传 `-DNDEBUG`。提交时去掉这两个选项，调试宏的参数不会求值。

```cpp
deque<int> dq{3,8,1};
priority_queue<int> pq;
for(int x:dq) pq.push(x);
debug(dq,pq);              // dq=[3,8,1], pq=[8,3,1]
debugl("堆顶为"<<pq.top(),dq.size());
```

每个容器最多预览 50 项。`deque` 从前往后看，`queue`、`priority_queue` 和 `stack` 先复制一份，再按弹出顺序打印。原容器不变，复制需要 O(n) 时间和空间。

- 用 `python3 tools/format.py --check basic/template.cpp` 检查排版。去掉 `--check` 可直接整理指定文件。脚本调用 `clang-format`，再收紧运算符和括号周围的空格。
- 用 `python3 tools/check-containers.py --bench` 跑哈希表和分组数组的对拍与计时，省略 `--bench` 只检查正确性。
- 用 `python3 tools/benchmark.py --baseline 5cbb60b --repeat 5` 复测。只测图论时加 `--suite graph`。用例和计时范围见[本机测试记录](PERFORMANCE.md)。

## 模板目录

### 基础

- [basic/template.cpp](basic/template.cpp)　`first_true` 和 `last_true` 在整数闭区间上二分，返回 `optional`，支持跨越 64 位有符号数的完整值域。
- [basic/gcc-fast.cpp](basic/gcc-fast.cpp) · [优化选项示例](basic/gcc-optimize.cpp) · [QOJ 专用片段](basic/gcc-qoj.cpp)　按目标 CPU、编译器与浮点要求选用。
- [sequence/basic.hpp](sequence/basic.hpp)　序列读写、增删、排序和基础变换。统计、单调栈和滑窗合用 [stats-window.hpp](sequence/stats-window.hpp)。
- [basic/debug.cpp](basic/debug.cpp)　需要完整输出时可额外加入。用 `-DLOCAL` 开启无预览上限的 `dbg(a,b,...)`。
- [basic/basic.hpp](basic/basic.hpp)
- [basic/fast-io.cpp](basic/fast-io.cpp)
- [basic/vector.cpp](basic/vector.cpp)

### 基本算法

- [algorithm/state-search.cpp](algorithm/state-search.cpp)　给出后继函数即可打表。`state_bfs(s,next)` 返回步数与前驱，`path_to(t)` 还原方案；`state_reachable` 枚举可达状态。`sg_solver` 支持无环博弈，能查询必胜态和获胜着法。显式给出博弈图时也可以用 [SG_Game](math/sprague-grundy.cpp)。
- [algorithm/enumeration.cpp](algorithm/enumeration.cpp)　`enum_partitions(n)` 枚举整数划分，`enum_subsets(mask)` 枚举子集，`enum_k_subsets(n,k,visit)` 枚举固定大小的子集。
- [algorithm/enumerate-trees.cpp](algorithm/enumerate-trees.cpp)　`enum_trees(n,visit)` 通过 Prüfer 序列枚举标号树，使用 [树的编解码扩展](tree/code.hpp)。划分、子集和标号树均可逐个回调，节省空间。
- [algorithm/grid.cpp](algorithm/grid.cpp)　`Grid<char>` 和 `Grid<int>` 均可读入、旋转、翻转和网格 BFS。`bfs_if(sources,passable,8)` 支持自定义通行条件，`bfs01(start,cost)` 接受 0/1 边权，负数表示禁行。前缀和用 `g.prefix_sum_2d().query_rect(...)`；矩形加先取 `auto d=g.diff_2d()`，多次 `add_rect` 后用 `d.values()` 还原。矩形为左闭右开。
- [sequence/lis.cpp](sequence/lis.cpp)　最长严格上升子序列长度 `LIS(a)`，最长不降用 `LIS(a,false)`
- [sequence/lcs.cpp](sequence/lcs.cpp)　最长公共子序列长度 `LCS(a,b)`，支持两个 vector 或两个 string
- [sequence/inversion-count.cpp](sequence/inversion-count.cpp)　逆序对数 `inv_count(a)`，返回 ll
- [sequence/window-min-max.cpp](sequence/window-min-max.cpp)　长为 k 的每个窗口的最小值、最大值 `window_min(a,k)`、`window_max(a,k)`
- [sequence/max-subarray.cpp](sequence/max-subarray.cpp)　非空连续子段的最大和 `max_subarray(a)`，要求 a 非空
- [algorithm/merge-intervals.cpp](algorithm/merge-intervals.cpp)　闭区间求并 `merge_intervals(a)`，返回排好序的不相交区间

### 数据生成

`rnd.choice(a)` 随机取一个值，`rnd.array(n,make)` 逐个调用 `make(i)`。需要约束树形时用 `gen_parent_tree(n,parent,relabel)`，传入的 `parent(v)` 返回 1 到 v−1 的父亲编号。

整数、实数、排列和字符串分别用 `rnd(l,r)`、`rnd.real(l,r)`、`gen_perm` 和 `gen_string`。树形可选 `gen_tree`、`gen_chain`、`gen_star`、`gen_caterpillar(n,spine)`。`gen_graph(n,m)` 默认连通，`gen_dag(n,m,true)` 生成弱连通 DAG。

在仓库内直接编译 [gen/gen.cpp](gen/gen.cpp)。需要复制到别处时，执行 `python3 tools/assemble.py gen/gen.cpp -o gen.cpp` 导出含随机数引擎的独立源文件。改文件末尾的 `generate()` 就能换成题目的输入格式。默认输出一棵随机带权树，首行为点数 `n`，接下来 `n-1` 行各有一条边 `u v w`。

```bash
g++ -std=gnu++17 -O2 gen/gen.cpp -o generator
./generator 42
```

可省略种子以使用时钟初始化。已有程序可以直接粘贴 [gen/gen.h](gen/gen.h)。
`rnd()` 返回 64 位无符号随机数，`rnd(l,r)` 在闭区间内均匀取整数，`rnd.set(seed)` 固定种子。
`gen_tree(n)` 返回点编号为 1 到 n 的随机树边集。

### 数据结构

- [分组数组](data-structure/static-lists.cpp)　`StaticLists<int> a(n,m)`。先 `a[u].push_back(v)`，最后 `a.build()`。保留插入顺序，每组连续存储，`a[u][j]` 常数时间读写。
- [前向星](data-structure/adj-list.cpp)　`AdjList<int> a(n,m)`。允许边插边查，默认头插倒序，第三个模板参数传 `true` 可保留顺序。`auto b=move(a).pack()` 原地整理，之后可用 `b[u][j]`。
- [分块哈希表](data-structure/hash-map.cpp)　`umap<ll,int> mp(n)` 预留 n 个键，`FixedUMap<ll,int,300000> cnt` 固定上限。支持 `for(auto &o:mp) ++o.second;`。参见[接口与 STL 对拍](tools/bench/containers.md)。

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

- [graph/basic.hpp](graph/basic.hpp)　`Graph<> g(n)` 建无向图，`Graph<true> g(n)` 建有向图。`g.read_wedge(m)` 默认读入 1-based 端点，后续查询也用 1-based 点号。按接口前的路径引入扩展。旧版全部方法可用 [graph/all.hpp](graph/all.hpp)。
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

- [tree/basic.hpp](tree/basic.hpp)　`Tree t(n); t.read_edge(n-1); t.hld_init(0);` 后可直接调用 `lca`、`dist`、`jump`，或用 `get_path_segments` 按路径方向拆成 DFS 序闭区间。换根查询使用 `rooted_lca(u,v,rt)` 和 `rooted_size(u,rt)`，泛型换根 DP 用 `rerooting<Info>(finish,lift)`。需要所有扩展时用 [tree/all.hpp](tree/all.hpp)。
- [tree/centroid-tree.cpp](tree/centroid-tree.cpp)　点分树。
- [tree/long-chain-decomposition.cpp](tree/long-chain-decomposition.cpp)　长链剖分。
- [tree/virtual-tree.cpp](tree/virtual-tree.cpp)　从关键点构建虚树，可传入兼容的树剖布局。
- [tree/cartesian-tree.cpp](tree/cartesian-tree.cpp)
- [tree/centroid-decomposition.cpp](tree/centroid-decomposition.cpp)
- [tree/divide-combine-tree.cpp](tree/divide-combine-tree.cpp)
- [tree/heavy-light-decomposition.cpp](tree/heavy-light-decomposition.cpp)

### 字符串

[cp::String](string/basic.hpp) 默认从 0 编号，直接使用普通字符串。要对一般序列调用这些算法，选 [sequence/string.hpp](sequence/string.hpp)。下面单独列出的旧版字符串模板使用各自的编号约定。

`AC`、`SAM`、`GSAM`、`PAM` 默认处理带前导空格的小写字符串。连续字符集可写成 `DenseAC<10,'0'>` 或 `DenseSAM<256,0>`。大字符集也可以使用 [稀疏自动机](sequence/string.hpp)。`border(s,0)`、`z_function(s,0)`、`Manacher::build(s,0)` 支持普通 0-based 串。

- [string/aho-corasick.cpp](string/aho-corasick.cpp)
- [string/generalized-suffix-automaton.cpp](string/generalized-suffix-automaton.cpp)
- [string/kmp-z.cpp](string/kmp-z.cpp)
- [string/lyndon.cpp](string/lyndon.cpp)
- [string/manacher.cpp](string/manacher.cpp)
- [string/palindromic-automaton.cpp](string/palindromic-automaton.cpp)
- [string/rolling-hash.cpp](string/rolling-hash.cpp)
- [string/runs.cpp](string/runs.cpp)
- [string/suffix-array.cpp](string/suffix-array.cpp)
- [string/suffix-automaton.cpp](string/suffix-automaton.cpp)　只统计出现次数可用 `build_counts(s)` 跳过后缀链接树的构造。

### 数学

- [math/big-decimal.cpp](math/big-decimal.cpp)　定点高精度小数，依赖高精度整数。
- [math/lucas.cpp](math/lucas.cpp)　小质数模用 `lucas(n,k,p)`。多次查询用 `Lucas cb(7); cb.C(23,7);`，结果为 3。建表时间和空间均为 O(p)，每次查询 O(logₚ n)。
- [math/composite-binomial.cpp](math/composite-binomial.cpp)　扩展 Lucas 用 `exlucas(n,k,m)`，支持任意正 `int` 模数。多次查询用 `ExLucas cb(72); cb.C(23,7);`，结果为 69。保留原名 `CompositeBinomial`。默认只为不超过 200 万的质数幂建表，可用第二个构造参数调整上限。单次函数和超出上限的部分直接连乘，若 k 和 n−k 都很大，优先为各质数幂建表。
- [math/sequence-inference.cpp](math/sequence-inference.cpp)　`reconstruct_rational(x,m)` 重构界内的最简分数；`berlekamp_massey(a)` 猜线性递推；`lagrange_interp(x,y,k)` 算第 k 处的插值。若横坐标是 0 到 n−1，可用 `lagrange_consecutive(y,k)` 线性求值。递推和插值可配合质数模的 [ModInt](math/mod-int.cpp)。
- [math/comb.cpp](math/comb.cpp)　汇总 [组合数学基础](math/basic.hpp) 及两个扩展。`Comb<> cb` 提供 `cb.C(n,k)`、`P`、`H`、`Lucas`、`Catalan`、`Stirling1`（无符号）和 `Stirling2`。小质数模可写 `Comb<ModInt<7>> cb`；旧底稿的全局 `C(k,n)` 参数顺序相反。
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
- [number-theory/congruences.cpp](number-theory/congruences.cpp)　扩展欧几里得、CRT / exCRT、最小非负离散对数 BSGS / exBSGS。已内嵌 [modular-arithmetic.cpp](number-theory/modular-arithmetic.cpp)。
- [number-theory/modular-roots.cpp](number-theory/modular-roots.cpp)　最小原根和 Cipolla 模平方根。已内嵌 [pollard-rho.cpp](number-theory/pollard-rho.cpp)，其中 `is_prime`、`factor`、`divisors` 支持无符号 64 位整数（分解与求约数要求正整数）。
- [number-theory/min25-sieve.cpp](number-theory/min25-sieve.cpp)　通用 `min25_sum`，传入质数处的函数分解和质数幂处的取值；文件开头给出欧拉函数前缀和示例。
- [number-theory/dujiao-sieve.cpp](number-theory/dujiao-sieve.cpp)
- [number-theory/floor-sum.cpp](number-theory/floor-sum.cpp)　`floor_sum(n,m,a,b)` 对 i=0 到 n−1 求和，`floor_sum(l,r,a,b,m)` 对非负闭区间求和。a、b 可为负数，结果为 `__int128`。
- [number-theory/linear-sieve.cpp](number-theory/linear-sieve.cpp)　`LinearSieve s(n)` 线性筛出 prime[1..m]、最小质因子 minp、欧拉函数 phi 与莫比乌斯函数 mu。与 Pollard-Rho 或 ModInt 组合时，可先定义 `LINEAR_SIEVE_NO_GLOBALS`，仅使用类接口。
- [number-theory/modular-arithmetic.cpp](number-theory/modular-arithmetic.cpp)
- [number-theory/pollard-rho.cpp](number-theory/pollard-rho.cpp)
- [number-theory/stern-brocot.cpp](number-theory/stern-brocot.cpp)

### 多项式

基础版与完整版可混贴。使用带 `-fast` 的版本须确认 Linux 评测机支持对应的 x86 指令集。Windows 上的 MinGW GCC 14.1 用 `-O2` 编译，`-O0` 下可能出现 AVX 栈对齐错误，调试时可用普通版。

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
- [geometry/circle.cpp](geometry/circle.cpp)　圆与直线或圆的交点、相交面积、切线、随机增量最小覆盖圆。公共代码已内嵌。
- [geometry/point.cpp](geometry/point.cpp)
- [geometry/basic.cpp](geometry/basic.cpp)
- [geometry/convex-hull.cpp](geometry/convex-hull.cpp)
- [geometry/convex-extreme.cpp](geometry/convex-extreme.cpp)
- [geometry/triangle-center.cpp](geometry/triangle-center.cpp)
- [geometry/line.cpp](geometry/line.cpp)
- [geometry/half-plane.cpp](geometry/half-plane.cpp)

辅助工具：[交互测试器](basic/interact.py)。
