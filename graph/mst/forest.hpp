#pragma once
#include "../basic.hpp"

// 最小生成森林。三种算法的结果均保留原图边号。
template<bool Directed>
struct Graph<Directed>::Forest{
	Weight cost;
	vector<int> id;
	int components;
};

template<bool Directed>
auto Graph<Directed>::edge_order() const -> vector<int>{
	vector<int> ids(edges.size());
	iota(ids.begin(),ids.end(),0);
	if(ids.size()<1024){
		sort(ids.begin(),ids.end(),[&](int i,int j){return edges[i].w<edges[j].w;});
		return ids;
	}
	// 基数排序。符号位取反后按无符号数比较，各条边相同的字节无需分配。
	using U=unsigned long long;
	U diff=0,first=edges.front().w;
	for(const auto &e:edges) diff|=U(e.w)^first;
	vector<int> tmp(ids.size());
	for(int shift=0;diff;shift+=8,diff>>=8){
		if(!(diff&255)) continue;
		auto digit=[&](int i){
			return ((U(edges[i].w)^(1ULL<<63))>>shift)&255;
		};
		int pos[256]{};
		for(int id:ids) ++pos[digit(id)];
		exclusive_scan(pos,pos+256,pos,0);
		for(int id:ids) tmp[pos[digit(id)]++]=id;
		ids.swap(tmp);
	}
	return ids;
}

template<bool Directed>
auto Graph<Directed>::mst_kruskal() const -> Forest{
	static_assert(!Directed,"Kruskal needs an undirected graph");
	Forest forest{0,{},n};
	UnionFind dsu(n);
	__int128 cost=0;
	forest.id.reserve(min(edges.size(),size_t(n)));
	for(int id:edge_order()){
		auto e=edges[id];
		if(!dsu.join(e.u,e.v)) continue;
		forest.id.push_back(id);
		cost+=e.w;
		if(--forest.components==1) break;
	}
	forest.cost=finite(cost);
	return forest;
}

template<bool Directed>
auto Graph<Directed>::mst_prim() const -> Forest{
	static_assert(!Directed,"Prim needs an undirected graph");
	using Item=tuple<Weight,int,int>;
	priority_queue<Item,vector<Item>,greater<Item>> heap;
	vector<char> used(n);
	vector<int> best(n,-1);
	Forest forest{0,{},0};
	__int128 cost=0;
	for(int s=0;s<n;++s)
		if(!used[s]){
			++forest.components;
			heap.emplace(0,s,-1);
			while(!heap.empty()){
				auto [w,u,id]=heap.top();
				heap.pop();
				if(used[u]) continue;
				used[u]=true;
				cost+=w;
				if(id!=-1) forest.id.push_back(id);
				for(auto a:adj[u]){
					int v=a.to;
					if(used[v]) continue;
					int prev=best[v];
					if(prev>=0&&tie(edges[prev].w,prev)<=tie(a.w,a.id)) continue;
					best[v]=a.id;
					heap.emplace(a.w,v,a.id);
				}
			}
		}
	forest.cost=finite(cost);
	return forest;
}

template<bool Directed>
auto Graph<Directed>::mst_boruvka() const -> Forest{
	static_assert(!Directed,"Boruvka needs an undirected graph");
	Forest forest{0,{},n};
	UnionFind dsu(n);
	__int128 cost=0;
	vector<int> best(n),root(n);
	vector<Weight> weight(n);
	while(forest.components>1){
		fill(best.begin(),best.end(),-1);
		// 一轮中的分量不变，每点只查一次根，选边时顺序扫描。
		for(int u=0;u<n;++u) root[u]=dsu.find(u);
		for(int i=0;i<(int)edges.size();++i){
			auto [u,v,w]=edges[i];
			u=root[u];
			v=root[v];
			if(u==v) continue;
			for(int x:{u,v})
				if(best[x]<0||w<weight[x]){
					best[x]=i;
					weight[x]=w;
				}
		}
		int previous_count=forest.components;
		for(int i:best)
			if(i!=-1&&dsu.join(edges[i].u,edges[i].v)){
				--forest.components;
				forest.id.push_back(i);
				cost+=edges[i].w;
			}
		if(previous_count==forest.components) break;
	}
	forest.cost=finite(cost);
	return forest;
}
