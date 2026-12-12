#pragma once
#include "scc.hpp"

// 割点、桥、双连通分量、圆方树和耳分解。
// 无向图 low-link，O(n+m)。按边编号识别父边，支持重边。
// 自环不影响点双分量，孤点各自构成单点分量。bridges 存原边编号。
template<bool Directed>
struct Graph<Directed>::LowLink{
	vector<int> bridges,cuts;
	vector<vector<int>> blocks;
};

// 仅求桥或割点时跳过点双列表的构造，链形图可省去 n-1 次小块分配。
template<bool Directed>
auto Graph<Directed>::low_link(bool collect_blocks) const -> LowLink{
	static_assert(!Directed,"low-link requires an undirected graph");
	LowLink result;
	vector<int> tin(n,-1),low(n),order;
	vector<char> cut(n);
	if(collect_blocks) order.reserve(n);
	vector<int> parent(collect_blocks?n:0,-1);

	// 栈中保留当前点、来边编号和下一条出边的下标。退栈时立即更新父亲。
	struct Frame{
		int u,edge,next;
	};

	vector<Frame> st;
	st.reserve(n);
	int time=0;
	auto enter=[&](int u,int edge){
		tin[u]=low[u]=time++;
		if(collect_blocks) order.push_back(u);
		st.push_back({u,edge,0});
	};
	for(int root=0;root<n;++root){
		if(tin[root]>=0) continue;
		int children=0;
		enter(root,-1);
		while(!st.empty()){
			int u=st.back().u,edge=st.back().edge;
			int &i=st.back().next;
			if(i<(int)adj[u].size()){
				auto a=adj[u][i++];
				if(a.id==edge) continue;
				int v=a.to;
				if(tin[v]<0){
					children+=(u==root);
					if(collect_blocks) parent[v]=u;
					enter(v,a.id);
				} else
					low[u]=min(low[u],tin[v]);
				continue;
			}
			st.pop_back();
			if(st.empty()) break;
			int p=st.back().u;
			low[p]=min(low[p],low[u]);
			if(low[u]>tin[p]) result.bridges.push_back(edge);
			if(low[u]>=tin[p]) cut[p]=true;
		}
		cut[root]=children>=2;
		if(collect_blocks&&!children) parent[root]=root;
	}
	// 进入顺序与点双编号一致。low 已完成使命，可原地改存分量编号。
	for(int u:order){
		int p=parent[u];
		if(p<0) continue;
		if(p==u){
			result.blocks.push_back({u});
		} else if(low[u]>=tin[p]){
			low[u]=(int)result.blocks.size();
			result.blocks.push_back({p,u});
		} else{
			low[u]=low[p];
			result.blocks[low[u]].push_back(u);
		}
	}
	for(int u=0;u<n;++u)
		if(cut[u]) result.cuts.push_back(u);
	return result;
}

template<bool Directed>
auto Graph<Directed>::bridges() const -> vector<int>{
	return low_link(false).bridges;
}

template<bool Directed>
auto Graph<Directed>::articulation_points() const -> vector<int>{
	return low_link(false).cuts;
}

template<bool Directed>
auto Graph<Directed>::vbcc() const -> vector<vector<int>>{
	return low_link().blocks;
}

// 点双连通要求至少三个点；单个点构成无桥连通图。
template<bool Directed>
auto Graph<Directed>::is_biconnected() const -> bool{
	return n>=3&&is_connected()&&articulation_points().empty();
}

template<bool Directed>
auto Graph<Directed>::is_edge_biconnected() const -> bool{
	return is_connected()&&bridges().empty();
}

template<bool Directed>
auto Graph<Directed>::ebcc() const -> vector<int>{
	vector<char> bridge(edges.size());
	for(int e:bridges()) bridge[e]=true;
	vector<int> id(n,-1),stack;
	int count=0;
	for(int r=0;r<n;++r)
		if(id[r]<0){
			id[r]=count++;
			stack.push_back(r);
			while(!stack.empty()){
				int u=stack.back();
				stack.pop_back();
				for(auto a:adj[u])
					if(!bridge[a.id]&&id[a.to]<0){
						id[a.to]=id[r];
						stack.push_back(a.to);
					}
			}
		}
	return id;
}

template<bool Directed>
auto Graph<Directed>::condense_ebcc() const -> Graph<false>{
	auto id=ebcc();
	Graph<false> forest(n?1+*max_element(id.begin(),id.end()):0);
	for(auto e:edges)
		if(id[e.u]!=id[e.v]) forest.add_edge(id[e.u],id[e.v],e.w);
	return forest;
}

// 圆点是原图的 0..n-1，方点 n+i 对应 vbcc()[i]。包含单点分量的方点。
template<bool Directed>
auto Graph<Directed>::build_block_cut_tree() const -> Graph<false>{
	auto blocks=vbcc();
	Graph<false> forest(n+(int)blocks.size());
	forest.edges.reserve(n+blocks.size());
	for(int i=0;i<(int)blocks.size();++i){
		forest.adj[n+i].reserve(blocks[i].size());
		for(int u:blocks[i]) forest.add_edge(n+i,u);
	}
	return forest;
}

// 点双连通无向图的开耳分解，O(n+m)。每只耳用经过的点序列表示。
// 首只耳是环，随后每只耳的两个端点均已出现。忽略自环，无解返回 nullopt。
template<bool Directed>
auto Graph<Directed>::ear_decomposition() const -> optional<vector<vector<int>>>{
	if(!is_biconnected()) return nullopt;
	auto d=dfs_forest();
	vector<char> used(n);
	vector<vector<int>> ears;
	for(int u:d.order){
		used[u]=true;
		for(auto a:adj[u]){
			int v=a.to;
			if(d.tin[v]<=d.tin[u]||a.id==d.parent_edge[v]) continue;
			vector<int> ear{u,v};
			while(!used[v]){
				used[v]=true;
				v=d.parent[v];
				ear.push_back(v);
			}
			ears.push_back(std::move(ear));
		}
	}
	return ears;
}
