#pragma once
#include "basic.hpp"

// 拓扑序。普通版本用队列，字典序版本用堆。
// Kahn 拓扑序。有环返回空序列；普通版本 O(n+m)，字典序版本 O(m+n log n)。
template<bool Directed>
auto Graph<Directed>::kahn(int order) const -> vector<int>{
	static_assert(Directed,"topological sorting needs a directed graph");
	vector<int> d=indegree,result,q;
	result.reserve(n);
	if(!order){
		// 普通拓扑序的输出数组本身就是队列。
		for(int u=0;u<n;++u)
			if(!d[u]) result.push_back(u);
		for(size_t i=0;i<result.size();++i)
			for(auto a:adj[result[i]])
				if(--d[a.to]==0) result.push_back(a.to);
		if((int)result.size()<n) result.clear();
		return result;
	}
	auto cmp=[order](int u,int v){
		return order<0?u>v:u<v;
	};
	auto push=[&](int u){
		q.push_back(u);
		push_heap(q.begin(),q.end(),cmp);
	};
	for(int u=0;u<n;++u)
		if(!d[u]) push(u);
	while(!q.empty()){
		pop_heap(q.begin(),q.end(),cmp);
		int u=q.back();
		q.pop_back();
		result.push_back(u);
		for(auto a:adj[u])
			if(--d[a.to]==0) push(a.to);
	}
	if((int)result.size()<n) result.clear();
	return result;
}

template<bool Directed>
auto Graph<Directed>::topo_sort() const -> vector<int>{
	return kahn(0);
}

template<bool Directed>
auto Graph<Directed>::lex_min_topo_sort() const -> vector<int>{
	return kahn(-1);
}

template<bool Directed>
auto Graph<Directed>::lex_max_topo_sort() const -> vector<int>{
	return kahn(1);
}

template<bool Directed>
auto Graph<Directed>::is_dag() const -> bool{
	if constexpr(Directed)
		return (int)topo_sort().size()==n;
	else
		return false;
}
