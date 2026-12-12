#pragma once
#include "../transform.hpp"

// 二分图判定、染色与奇环。
// 二分染色与奇环按无向邻接关系计算。返回 {颜色, 空} 或 {空, 奇环}。
template<bool Directed>
auto Graph<Directed>::bipartition() const -> pair<vector<int>,vector<int>>{
	if constexpr(Directed) return to_undirected().bipartition();
	vector<int> color(n,-1),parent(n,-1),q;
	q.reserve(n);
	for(int r=0;r<n;++r)
		if(color[r]<0){
			color[r]=0;
			q.assign(1,r);
			for(size_t i=0;i<q.size();++i){
				int u=q[i];
				for(auto a:adj[u]){
					int v=a.to;
					if(color[v]<0){
						color[v]=color[u]^1;
						parent[v]=u;
						q.push_back(v);
					} else if(color[u]==color[v]){
						// BFS 边的两端最多相差一层，同色时两端必在同一层。
						vector<int> left{u},right{v};
						while(left.back()!=right.back()){
							left.push_back(parent[left.back()]);
							right.push_back(parent[right.back()]);
						}
						right.pop_back();
						left.insert(left.end(),right.rbegin(),right.rend());
						left.push_back(u);
						return {{},left};
					}
				}
			}
		}
	return {move(color),vector<int>{}};
}

template<bool Directed>
auto Graph<Directed>::get_bipartite_color() const -> vector<int>{
	return bipartition().first;
}

template<bool Directed>
auto Graph<Directed>::is_bipartite() const -> bool{
	return bipartition().second.empty();
}

template<bool Directed>
auto Graph<Directed>::find_odd_cycle() const -> vector<int>{
	return bipartition().second;
}
