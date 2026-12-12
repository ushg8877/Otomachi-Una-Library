#pragma once
#include "basic.hpp"

// 弦图、基环图、短环计数与传递闭包。
// 特殊图。取底层简单无向图的邻接表，去掉自环并合并重边，O(n+m)。
template<bool Directed>
auto Graph<Directed>::simple_neighbors() const -> vector<vector<int>>{
	static_assert(!Directed,"requires an undirected graph");
	vector<vector<int>> g(n);
	vector<int> seen(n,-1);
	for(int u=0;u<n;++u){
		g[u].reserve(min(adj[u].size(),size_t(n)));
		for(auto a:adj[u])
			if(a.to!=u&&seen[a.to]!=u){
				seen[a.to]=u;
				g[u].push_back(a.to);
			}
	}
	return g;
}

// MCS 构造并验证完美消除序列，O(n+m)。
// 若底层简单图不是弦图，返回 nullopt。
template<bool Directed>
auto Graph<Directed>::chordal_peo() const -> optional<vector<int>>{
	auto g=simple_neighbors();
	vector<int> peo(n),rank(n,-1),count(n);
	vector<vector<int>> bucket(n+1);
	vector<int> head(n,-1),next(n);
	bucket[0].reserve(n);
	for(int u=0;u<n;++u) bucket[0].push_back(u);
	int mx=0;
	for(int i=n-1;i>=0;){
		while(bucket[mx].empty()) --mx;
		int u=bucket[mx].back();
		bucket[mx].pop_back();
		if(rank[u]!=-1||count[u]!=mx) continue;
		rank[u]=i;
		peo[i--]=u;
		for(int v:g[u])
			if(rank[v]<0){
				bucket[++count[v]].push_back(v);
				mx=max(mx,count[v]);
			}
	}
	for(int u=0;u<n;++u){
		int p=-1;
		for(int v:g[u])
			if(rank[v]>rank[u]&&(p<0||rank[v]<rank[p])) p=v;
		if(p>=0){
			next[u]=head[p];
			head[p]=u;
		}
	}
	vector<int> seen(n,-1);
	for(int p=0;p<n;++p){
		for(int v:g[p]) seen[v]=p;
		for(int u=head[p];u>=0;u=next[u])
			for(int v:g[u])
				if(v!=p&&rank[v]>rank[u]&&seen[v]!=p) return nullopt;
	}
	return peo;
}

template<bool Directed>
auto Graph<Directed>::is_chordal() const -> bool{
	return chordal_peo().has_value();
}

// 有向图要求每个点恰有一个后继；无向图要求每个分量恰有一个环。
// 自环和两条平行边都可以构成环。判定与分解均为 O(n+m)。
template<bool Directed>
auto Graph<Directed>::is_functional() const -> bool{
	if constexpr(Directed){
		for(auto &arcs:adj)
			if(arcs.size()!=1) return false;
	} else{
		auto id=connected_components();
		vector<int> balance(n);
		for(int c:id) --balance[c];
		for(auto e:edges) ++balance[id[e.u]];
		for(int x:balance)
			if(x) return false;
	}
	return true;
}

template<bool Directed>
struct Graph<Directed>::FunctionalDecomposition{
	vector<vector<int>> cycles;  // 环上各点按环的次序排列，末尾不重复起点
	vector<int> id,root,depth; // 所在分量、进入环的点、到环的边数
};

template<bool Directed>
auto Graph<Directed>::decompose_functional_graph() const -> optional<FunctionalDecomposition>{
	if(!is_functional()) return nullopt;
	vector<int> degree(n),peel,next(n,-1);
	peel.reserve(n);
	for(int u=0;u<n;++u){
		degree[u]=Directed?in_deg(u):(int)adj[u].size();
		if(degree[u]==(Directed?0:1)) peel.push_back(u);
	}
	for(size_t i=0;i<peel.size();++i){
		int u=peel[i];
		degree[u]=-1;
		for(auto a:adj[u])
			if(degree[a.to]>=0){
				next[u]=a.to;
				if(--degree[a.to]==(Directed?0:1)) peel.push_back(a.to);
			}
	}
	FunctionalDecomposition f;
	f.id.assign(n,-1);
	f.root.resize(n);
	f.depth.assign(n,0);
	for(int s=0;s<n;++s)
		if(degree[s]>=0&&f.id[s]<0){
			vector<int> cycle;
			int u=s,incoming=-1;
			do{
				f.id[u]=(int)f.cycles.size();
				f.root[u]=u;
				cycle.push_back(u);
				for(auto a:adj[u])
					if(degree[a.to]>=0&&(Directed||a.id!=incoming)){
						u=a.to;
						incoming=a.id;
						break;
					}
			} while(u!=s);
			f.cycles.push_back(std::move(cycle));
		}
	for(auto it=peel.rbegin();it!=peel.rend();++it){
		int u=*it,v=next[u];
		f.id[u]=f.id[v];
		f.root[u]=f.root[v];
		f.depth[u]=f.depth[v]+1;
	}
	return f;
}

// 直接按行压紧去重后的邻接表。key 按度数、点号排序，两类短环计数共用。
template<bool Directed>
struct Graph<Directed>::SimpleAdj{
	vector<size_t> head;
	vector<int> to;
	vector<unsigned long long> key;

	explicit SimpleAdj(const Graph &graph):head(graph.n+1),key(graph.n){
		vector<int> seen(graph.n,-1);
		to.reserve(2*graph.edges.size());
		for(int u=0;u<graph.n;++u){
			for(auto e:graph.adj[u])
				if(u!=e.to&&seen[e.to]!=u){
					seen[e.to]=u;
					to.push_back(e.to);
				}
			head[u+1]=to.size();
			key[u]=((head[u+1]-head[u])*(1ULL<<32))|u;
		}
	}
};

// 统计底层简单图的三元环、四元环，每个无向环只计一次。
// 按照度数定向，两种计数的时间复杂度均为 O(n + m sqrt(m))。
template<bool Directed>
auto Graph<Directed>::count_triangles() const -> long long{
	static_assert(!Directed,"requires an undirected graph");
	auto [head,to,key]=SimpleAdj(*this);
	size_t used=0;
	for(int u=0;u<n;++u){
		size_t begin=head[u];
		head[u]=used;
		for(size_t j=begin;j<head[u+1];++j)
			if(key[u]<key[to[j]]) to[used++]=to[j];
	}
	head[n]=used;
	long long answer=0;
	vector<int> seen(n,-1);
	for(int u=0;u<n;++u){
		for(size_t j=head[u];j<head[u+1];++j) seen[to[j]]=u;
		for(size_t j=head[u];j<head[u+1];++j){
			int v=to[j];
			for(size_t k=head[v];k<head[v+1];++k) answer+=seen[to[k]]==u;
		}
	}
	return answer;
}

template<bool Directed>
auto Graph<Directed>::count_4_cycles() const -> long long{
	static_assert(!Directed,"requires an undirected graph");
	auto [head,to,key]=SimpleAdj(*this);
	vector<int> paths(n),touched;
	long long answer=0;
	for(int u=0;u<n;++u){
		for(size_t j=head[u];j<head[u+1];++j){
			int v=to[j];
			if(key[v]>key[u]) continue;
			for(size_t k=head[v];k<head[v+1];++k){
				int w=to[k];
				if(key[w]>=key[u]) continue;
				if(!paths[w]) touched.push_back(w);
				answer+=paths[w]++;
			}
		}
		for(int w:touched) paths[w]=0;
		touched.clear();
	}
	return answer;
}

// 自反传递闭包。用 reach[u][v/64] >> (v%64) & 1 查询 u 能否到达 v。
// 时间 O(n^2 ceil(n/64) + m)，空间 O(n ceil(n/64)) 个机器字。
template<bool Directed>
auto Graph<Directed>::transitive_closure() const -> vector<vector<unsigned long long>>{
	int words=n/64+(n%64!=0);
	vector<vector<unsigned long long>> reach(n,vector<unsigned long long>(words));
	for(int u=0;u<n;++u){
		reach[u][u/64]|=1ULL<<(u%64);
		for(auto a:adj[u]) reach[u][a.to/64]|=1ULL<<(a.to%64);
	}
	for(int k=0;k<n;++k)
		for(int u=0;u<n;++u)
			if((reach[u][k/64]>>(k%64))&1)
				for(int i=0;i<words;++i) reach[u][i]|=reach[k][i];
	return reach;
}
