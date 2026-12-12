#pragma once
#include "../transform.hpp"

// 最大团与最大独立集。
// 按贪心着色上界剪枝求最大团，最坏指数时间。忽略自环并合并重边。
template<bool Directed>
auto Graph<Directed>::max_clique() const -> vector<int>{
	static_assert(!Directed,"clique requires an undirected graph");
	if(n<=64){
		// 小图中取交集和贪心染色都只需一个机器字。
		vector<unsigned long long> adj_mask(n);
		for(auto e:edges)
			if(e.u!=e.v){
				adj_mask[e.u]|=1ULL<<e.v;
				adj_mask[e.v]|=1ULL<<e.u;
			}
		vector<int> path,best;
		auto expand=[&](auto &&self,unsigned long long cand) -> void{
			int order[64],bound[64],count=0,color=0;
			for(auto rest=cand;rest;){
				++color;
				auto group=rest;
				while(group){
					int v=__builtin_ctzll(group);
					group&=group-1;
					group&=~adj_mask[v];
					rest^=1ULL<<v;
					order[count]=v;
					bound[count++]=color;
				}
			}
			while(count){
				--count;
				if(path.size()+bound[count]<=best.size()) return;
				int u=order[count];
				cand^=1ULL<<u;
				path.push_back(u);
				if(path.size()>best.size()) best=path;
				if(cand&adj_mask[u]) self(self,cand&adj_mask[u]);
				path.pop_back();
			}
		};
		expand(expand,n==64?~0ULL:(1ULL<<n)-1);
		return best;
	}
	vector<vector<char>> linked(n,vector<char>(n));
	for(auto e:edges)
		if(e.u!=e.v) linked[e.u][e.v]=linked[e.v][e.u]=true;
	vector<int> best,path,candidates(n);
	iota(candidates.begin(),candidates.end(),0);
	auto search=[&](auto &&self,vector<int> c) -> void{
		vector<int> order,bound;
		for(int color=1;!c.empty();++color){
			vector<int> group,rest;
			for(int u:c){
				if(any_of(group.begin(),group.end(),[&](int v){return linked[u][v];}))
					rest.push_back(u);
				else
					group.push_back(u),order.push_back(u),bound.push_back(color);
			}
			c.swap(rest);
		}
		for(int i=(int)order.size()-1;i>=0;--i){
			if((int)path.size()+bound[i]<=(int)best.size()) return;
			int u=order[i];
			path.push_back(u);
			if(path.size()>best.size()) best=path;
			vector<int> next;
			for(int j=0;j<i;++j)
				if(linked[u][order[j]]) next.push_back(order[j]);
			if(!next.empty()) self(self,std::move(next));
			path.pop_back();
		}
	};
	search(search,std::move(candidates));
	return best;
}

template<bool Directed>
auto Graph<Directed>::max_independent_set() const -> vector<int>{
	return complement().max_clique();
}
