#pragma once
#include "../basic.hpp"
#include "../steiner-tree.cpp"

// 非负无向图的斯坦纳树。
// 非负无向图，小终端集的最小连接代价，无解为 -1。复用 graph/steiner-tree.cpp。
template<bool Directed>
auto Graph<Directed>::steiner_tree(vector<int> terminals) const -> Weight{
	static_assert(!Directed,"Steiner DP needs an undirected graph");
	Steiner_Tree solver;
	solver.setN(n);
	for(auto e:edges) solver.add_edge(e.u+1,e.v+1,e.w);
	for(int &v:terminals) ++v;
	return solver.solve(move(terminals));
}
