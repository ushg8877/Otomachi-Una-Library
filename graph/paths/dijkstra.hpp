#pragma once
#include "../basic.hpp"

// 非负边权最短路。g.dijkstra(s) 只求距离，g.dijkstra_paths(s) 同时记录前驱。
template<bool Directed>
auto Graph<Directed>::zero_one_bfs(int s) const -> vector<Weight>{
	vector<Weight> d(n,INF);
	deque<pair<int,int>> q;
	d.at(s)=0;
	q.emplace_back(0,s);
	while(!q.empty()){
		auto [du,u]=q.front();
		q.pop_front();
		if(du!=d[u]) continue;
		for(auto [v,id,w]:adj[u]){
			assert(w==0||w==1);
			if(du+w>=d[v]) continue;
			d[v]=du+w;
			if(w)
				q.emplace_back(d[v],v);
			else
				q.emplace_front(d[v],v);
		}
	}
	return d;
}

template<bool Directed>
struct Graph<Directed>::Paths{
	vector<Weight> dist;
	vector<int> parent;
	bool negative_cycle;

	// 单次搜索后可多次还原路径，O(路径长度)。
	vector<int> path_to(int t) const{
		if(dist.at(t)==INF||dist[t]==NEG_INF) return {};
		vector<int> path;
		for(int u=t;u!=-1;u=parent[u]) path.push_back(u);
		std::reverse(path.begin(),path.end());
		return path;
	}
};

// 单调非负整数键，按与上次取出值最高的不同位分桶。
// 只要 0 号桶非空即可直接取最小值，否则仅重分第一个非空桶。
template<bool Directed>
struct Graph<Directed>::DistanceQueue{
	using Item=pair<ll,int>;
	array<vector<Item>,64> bucket;
	unsigned long long mask=0;
	ll last=0;

	bool empty() const{return mask==0;}

	void emplace(ll d,int u){
		unsigned long long x=d^last;
		int i=x?64-__builtin_clzll(x):0;
		mask|=1ULL<<i;
		bucket[i].emplace_back(d,u);
	}

	Item pop(){
		if(!(mask&1)){
			int i=__builtin_ctzll(mask);
			auto &b=bucket[i];
			last=b.front().first;
			for(auto [d,u]:b) last=min(last,d);
			mask^=1ULL<<i;
			for(auto [d,u]:b) emplace(d,u);
			b.clear();
		}
		Item item=bucket[0].back();
		bucket[0].pop_back();
		if(bucket[0].empty()) mask^=1;
		return item;
	}
};

template<bool Directed>
template<bool Record>
auto Graph<Directed>::run_dijkstra(int s,int skip) const -> Paths{
	vector<Weight> dist(n,INF);
	vector<int> parent(Record?n:0,-1);
	DistanceQueue heap;
	dist.at(s)=0;
	heap.emplace(0,s);
	while(!heap.empty()){
		auto [du,u]=heap.pop();
		if(du!=dist[u]) continue;
		for(auto [v,id,w]:adj[u]){
			if(id==skip) continue;
			assert(w>=0);
			if(w>=dist[v]-du) continue;
			dist[v]=du+w;
			if constexpr(Record) parent[v]=u;
			heap.emplace(dist[v],v);
		}
	}
	return {move(dist),move(parent),false};
}

// 非负边权，64 位基数堆。每个入堆元素最多重分 63 次，等距时保留先发现的路径。
// skip 屏蔽一条原边。auto result=g.dijkstra_paths(s); auto vertices=result.path_to(t);
template<bool Directed>
auto Graph<Directed>::dijkstra_paths(int s,int skip) const -> Paths{
	return run_dijkstra<true>(s,skip);
}

template<bool Directed>
auto Graph<Directed>::dijkstra(int s) const -> vector<Weight>{
	return run_dijkstra<false>(s).dist;
}
