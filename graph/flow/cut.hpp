#pragma once
#include "max-flow.hpp"

// 无向图最小割树与全局最小割。
// Gomory-Hu：树上路径最小边权等于两点最小割。n-1 次最大流。
template<bool Directed>
auto Graph<Directed>::gomory_hu_tree() const -> Graph<false>{
	static_assert(!Directed,"undirected graph required");
	Graph<false> tree(n);
	vector<int> parent(n);
	vector<long long> value(n);
	CutNetwork net(*this);
	for(int u=1;u<n;++u){
		int p=parent[u];
		// 无向弧对的总余量恒为两倍原容量，只复原余量，不重建邻接表。
		if(u>1)
			for(size_t i=0;i<net.arc.size();++i){
				auto &e=net.arc[i];
				if(i<e.rev){
					auto &r=net.arc[e.rev];
					e.left=r.left=(e.left+r.left)/2;
				}
			}
		long long f=net.solve(u,p);
		for(int v=u+1;v<n;++v)
			if(parent[v]==p&&net.level[v]>=0) parent[v]=u;
		if(net.level[parent[p]]>=0){
			parent[u]=parent[p];
			parent[p]=u;
			value[u]=value[p];
			value[p]=f;
		} else
			value[u]=f;
	}
	for(int u=1;u<n;++u) tree.add_edge(u,parent[u],value[u]);
	return tree;
}

// Stoer-Wagner 全局最小割，返回 {割值, 一侧标记}。O(n^3) 时间、O(n^2) 空间。
template<bool Directed>
auto Graph<Directed>::global_min_cut() const -> pair<long long,vector<char>>{
	static_assert(!Directed,"undirected graph required");
	vector<char> side(n);
	if(n<2) return {0,side};
	vector<vector<long long>> w(n,vector<long long>(n));
	vector<int> active(n);
	iota(active.begin(),active.end(),0);
	vector<vector<int>> group(n);
	for(int u:active) group[u]={u};
	for(auto e:edges){
		assert(e.w>=0);
		if(e.u!=e.v) w[e.u][e.v]+=e.w,w[e.v][e.u]+=e.w;
	}
	long long best=LLONG_MAX;
	vector<long long> weight(n);
	vector<int> pending;
	while(active.size()>=2){
		fill(weight.begin(),weight.end(),0);
		pending=active;
		int prev=-1;
		while(!pending.empty()){
			// 候选数组只保留未选点，交换到末尾后删除。
			size_t at=0;
			for(size_t i=1;i<pending.size();++i)
				if(weight[pending[i]]>weight[pending[at]]) at=i;
			int u=pending[at];
			pending[at]=pending.back();
			pending.pop_back();
			if(pending.empty()){
				if(active.size()==(size_t)n||weight[u]<best){
					best=weight[u];
					fill(side.begin(),side.end(),false);
					for(int v:group[u]) side[v]=true;
				}
				for(int v:active)
					if(v!=prev&&v!=u) w[prev][v]=w[v][prev]=w[prev][v]+w[u][v];
				group[prev].insert(group[prev].end(),group[u].begin(),group[u].end());
				active.erase(find(active.begin(),active.end(),u));
				break;
			}
			prev=u;
			for(int v:pending) weight[v]+=w[u][v];
		}
	}
	return {best,side};
}
