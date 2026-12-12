#pragma once
#include "../topo.hpp"

// 强连通分量、缩点、布尔可满足性与环。
// 迭代 Tarjan，O(n+m) 时间，O(n) 辅助空间。跨分量边 u -> v 满足 id[u] < id[v]。
template<bool Directed>
auto Graph<Directed>::scc() const -> vector<int>{
	if constexpr(!Directed) return connected_components();
	vector<int> dfn(n,-1),low(n),id(n),component_stack;
	component_stack.reserve(n);

	struct Frame{
		int u,next;
	};

	vector<Frame> dfs_stack;
	dfs_stack.reserve(n);
	int timer=0,count=0;
	auto enter=[&](int u){
		dfn[u]=low[u]=timer++;
		component_stack.push_back(u);
		dfs_stack.push_back({u,0});
	};
	for(int s=0;s<n;++s)
		if(dfn[s]<0){
			enter(s);
			while(!dfs_stack.empty()){
				int u=dfs_stack.back().u;
				// 已经出栈的点将 dfn 置为 n，遇到它时自然不会减小 low。
				int &i=dfs_stack.back().next;
				if(i<(int)adj[u].size()){
					int v=adj[u][i++].to;
					if(dfn[v]<0)
						enter(v);
					else
						low[u]=min(low[u],dfn[v]);
					continue;
				}
				dfs_stack.pop_back();
				if(!dfs_stack.empty()){
					int p=dfs_stack.back().u;
					low[p]=min(low[p],low[u]);
				}
				if(low[u]!=dfn[u]) continue;
				int v;
				do{
					v=component_stack.back();
					component_stack.pop_back();
					dfn[v]=n;
					id[v]=count;
				} while(v!=u);
				++count;
			}
		}
	for(int &c:id) c=count-1-c;
	return id;
}

// 空图无连通分量，返回 false。有向图传 strong=true 检查强连通。
template<bool Directed>
auto Graph<Directed>::is_connected(bool strong) const -> bool{
	if(!n) return false;
	auto id=Directed&&strong?scc():connected_components();
	return *max_element(id.begin(),id.end())==0;
}

// 缩点后编号与 scc() 一致，保留分量间的平行边及边权。
template<bool Directed>
auto Graph<Directed>::condense_scc() const -> Graph<true>{
	auto id=scc();
	Graph<true> dag(n?1+*max_element(id.begin(),id.end()):0);
	if(dag.n<2) return dag;
	for(auto e:edges)
		if(id[e.u]!=id[e.v]) dag.add_edge(id[e.u],id[e.v],e.w);
	return dag;
}

// 2-SAT 蕴含图有 2*k 个点，2*i 表示变量 i 为假，2*i+1 表示为真。
// 加入子句 (a 或 b)，a、b 均使用上述文字编号。
template<bool Directed>
auto Graph<Directed>::add_clause(int a,int b) -> void{
	static_assert(Directed,"2-SAT requires a directed implication graph");
	add_edge(a^1,b);
	add_edge(b^1,a);
}

// O(n+m)。有解返回每个变量的 0/1 取值，无解返回 nullopt。
template<bool Directed>
auto Graph<Directed>::two_sat() const -> optional<vector<int>>{
	static_assert(Directed,"2-SAT requires a directed implication graph");
	assert(n%2==0);
	auto id=scc();
	vector<int> value(n/2);
	for(int i=0;i<n;i+=2){
		if(id[i]==id[i+1]) return nullopt;
		value[i/2]=id[i]<id[i+1];
	}
	return value;
}

// 忽略边的方向，按保留自环和重边的无向图判断。O(n+m)。
template<bool Directed>
auto Graph<Directed>::is_forest() const -> bool{
	if(n&&edges.size()>=size_t(n)) return false;
	UnionFind dsu(n);
	for(auto e:edges)
		if(!dsu.join(e.u,e.v)) return false;
	return true;
}

template<bool Directed>
auto Graph<Directed>::is_tree() const -> bool{
	return n&&edges.size()==size_t(n-1)&&is_connected();
}

// 环以首尾相同的点序列表示，自环返回 {u,u}。O(n+m)。
template<bool Directed>
auto Graph<Directed>::find_cycle() const -> vector<int>{
	auto d=dfs_forest();
	for(int u:d.order)
		for(auto a:adj[u]){
			if(!Directed&&a.id==d.parent_edge[u]) continue;
			int v=a.to;
			if(d.tin[v]>d.tin[u]||d.tin[u]>=d.end[v]) continue;
			vector<int> cycle{u};
			while(cycle.back()!=v) cycle.push_back(d.parent[cycle.back()]);
			std::reverse(cycle.begin(),cycle.end());
			cycle.push_back(v);
			return cycle;
		}
	return {};
}

template<bool Directed>
auto Graph<Directed>::has_cycle() const -> bool{
	if constexpr(Directed) return !is_dag();
	return !is_forest();
}
