#pragma once
#include "basic.hpp"

// 矩阵、网格读入和图的变换。无向图的邻接矩阵须对称。
// 无向矩阵应对称，只取上三角（含对角线），no_edge 表示无边。
template<bool Directed>
auto Graph<Directed>::read_matrix(Weight no_edge,istream &in) -> void{
	for(int u=0;u<n;++u)
		for(int v=0;v<n;++v){
			Weight w;
			in>>w;
			if(w!=no_edge&&(Directed||u<=v)) add_edge(u,v,w);
		}
}

// 重建为 h*w 个点。读 h 行字符，(r,c) 的编号为 r*w+c，墙保留为孤点。
template<bool Directed>
auto Graph<Directed>::read_grid(int h,int w,int dirs,char wall,istream &in) -> void{
	assert(h>=0&&w>0&&1LL*h*w<=INT_MAX&&(dirs==4||dirs==8));
	vector<string> grid(h);
	for(auto &row:grid){
		in>>row;
		assert((int)row.size()==w);
	}
	resize(h*w);
	const int dr[]={-1,0,1,0,-1,-1,1,1},dc[]={0,1,0,-1,-1,1,-1,1};
	for(int r=0;r<h;++r)
		for(int c=0;c<w;++c)
			if(grid[r][c]!=wall){
				for(int k=0;k<dirs;++k){
					int a=r+dr[k],b=c+dc[k],u=r*w+c;
					if(a<0||a>=h||b<0||b>=w||grid[a][b]==wall) continue;
					if(Directed||u<a*w+b) add_edge(u,a*w+b);
				}
			}
}

template<bool Directed>
auto Graph<Directed>::reverse() const -> Graph{
	Graph g(n);
	g.reserve_edges(edges.size());
	for(int u=0;u<n;++u) g.adj[u].reserve(in_deg(u));
	for(auto e:edges) g.add_edge(e.v,e.u,e.w);
	return g;
}

template<bool Directed>
auto Graph<Directed>::to_undirected() const -> Graph<false>{
	Graph<false> g(n);
	g.reserve_edges(edges.size());
	for(int u=0;u<n;++u) g.adj[u].reserve(deg(u));
	for(auto e:edges) g.add_edge(e.u,e.v,e.w);
	return g;
}

// 按简单图取补，无自环，边权为 1。O(n^2+m)。
template<bool Directed>
auto Graph<Directed>::complement() const -> Graph{
	Graph g(n);
	vector<int> seen(n,-1);
	for(int u=0;u<n;++u){
		for(auto a:adj[u]) seen[a.to]=u;
		for(int v=Directed?0:u+1;v<n;++v)
			if(u!=v&&seen[v]!=u) g.add_edge(u,v);
	}
	return g;
}
