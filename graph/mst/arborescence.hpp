#pragma once
#include "../basic.hpp"
#include "../directed-mst.cpp"

// 最小树形图。原图从 0 编号，内部转换为求解器的编号。
// 最小外向树形图。复用 graph/directed-mst.cpp；返回原图的入边 id，根为 -1。
template<bool Directed>
struct Graph<Directed>::Arborescence{
	__int128 cost;
	vector<int> incoming;
};

template<bool Directed>
auto Graph<Directed>::directed_mst(int root) const -> optional<Arborescence>{
	static_assert(Directed,"an arborescence needs directed edges");
	Directed_MST solver;
	solver.setN(n);
	solver.e.reserve(edges.size()+1);
	for(auto e:edges) solver.add_edge(e.u+1,e.v+1,e.w);
	auto res=solver.solve(root+1);
	if(!res.ok) return nullopt;
	vector<int> id(n);
	for(int v=0;v<n;++v) id[v]=res.id[v+1]-1;
	return Arborescence{res.cost,move(id)};
}
