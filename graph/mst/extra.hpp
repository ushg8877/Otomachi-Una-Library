#pragma once
#include "forest.hpp"

// 严格次小生成树、重构树与生成树计数。
// 严格次小生成树权值，图不连通或所有生成树等权时为 nullopt。O((n+m) log(n+m))。
template<bool Directed>
auto Graph<Directed>::second_mst() const -> optional<Weight>{
	auto mst=mst_kruskal();
	if(mst.components!=1) return nullopt;
	Graph tree(n);
	vector<char> used(edges.size());
	for(int id:mst.id){
		auto e=edges[id];
		tree.add_edge(e.u,e.v,e.w);
		used[id]=true;
	}

	// 加入一个非树边后只能删掉环中的一条树边。若环上最大权等于新边权，
	// 必须改删严格次大者，才能使生成树总权严格增加。
	struct MaxTwo{
		__int128 hi=-BIG,lo=-BIG;

		void add(__int128 x){
			if(x>hi){
				lo=hi;
				hi=x;
			} else if(x<hi)
				lo=max(lo,x);
		}

		void merge(MaxTwo x){
			add(x.hi);
			add(x.lo);
		}
	};

	int levels=1;
	while((1LL<<levels)<=n) ++levels;
	vector<vector<int>> up(1,vector<int>(n));
	vector<vector<MaxTwo>> maxima(1,vector<MaxTwo>(n));
	vector<int> depth(n,-1),q{0};
	q.reserve(n);
	depth[0]=0;
	for(size_t i=0;i<q.size();++i){
		int u=q[i];
		for(auto a:tree.adj[u])
			if(depth[a.to]<0){
				up[0][a.to]=u;
				maxima[0][a.to].add(a.w);
				depth[a.to]=depth[u]+1;
				q.push_back(a.to);
			}
	}
	// 只建树高用得到的倍增层，避免浅树存储整份 O(n log n) 的路径信息。
	while(levels>1&&(1LL<<(levels-1))>depth[q.back()]) --levels;
	up.resize(levels);
	maxima.resize(levels);
	for(int k=1;k<levels;++k){
		up[k].resize(n);
		maxima[k].resize(n);
		for(int u=0;u<n;++u){
			int mid=up[k-1][u];
			up[k][u]=up[k-1][mid];
			maxima[k][u]=maxima[k-1][u];
			maxima[k][u].merge(maxima[k-1][mid]);
		}
	}
	__int128 best=BIG;
	for(int id=0;id<(int)edges.size();++id)
		if(!used[id]){
			auto [u,v,w]=edges[id];
			MaxTwo path_maxima;
			if(depth[u]<depth[v]) swap(u,v);
			int diff=depth[u]-depth[v];
			for(;diff;diff&=diff-1){
				int k=__builtin_ctz(diff);
				path_maxima.merge(maxima[k][u]);
				u=up[k][u];
			}
			if(u!=v){
				for(int k=levels-1;k>=0;--k)
					if(up[k][u]!=up[k][v]){
						path_maxima.merge(maxima[k][u]);
						path_maxima.merge(maxima[k][v]);
						u=up[k][u];
						v=up[k][v];
					}
				path_maxima.merge(maxima[0][u]);
				path_maxima.merge(maxima[0][v]);
			}
			auto removed=w==path_maxima.hi?path_maxima.lo:path_maxima.hi;
			if(removed!=-BIG) best=min(best,(__int128)mst.cost+w-removed);
		}
	if(best==BIG) return nullopt;
	return finite(best);
}

// Kruskal 重构森林。叶子 0..n-1，后建点为合并点，weight 为该次合并的边权。
// parent[root]=-1，child 按左右孩子编号存储，叶子的两个孩子均为 -1。
template<bool Directed>
struct Graph<Directed>::Reconstruction{
	vector<int> parent;
	vector<array<int,2>> child;
	vector<Weight> weight;
};

template<bool Directed>
auto Graph<Directed>::kruskal_rebuild_tree() const -> Reconstruction{
	static_assert(!Directed,"Kruskal reconstruction needs an undirected graph");
	Reconstruction r{vector<int>(n,-1),vector<array<int,2>>(n,{-1,-1}),vector<Weight>(n)};
	UnionFind uf(n);
	vector<int> root(n);
	iota(root.begin(),root.end(),0);
	for(int id:edge_order()){
		auto [u,v,w]=edges[id];
		u=uf.find(u);
		v=uf.find(v);
		if(u==v) continue;
		int a=root[u],b=root[v],p=r.parent.size();
		r.parent[a]=r.parent[b]=p;
		r.parent.push_back(-1);
		r.child.push_back({a,b});
		r.weight.push_back(w);
		uf.join(u,v);
		root[uf.find(u)]=p;
		if(r.parent.size()==2ULL*n-1) break;
	}
	return r;
}

// 矩阵树定理，无向多重图（忽略自环与边权），按给定质数取模。O(n^3)。
template<bool Directed>
auto Graph<Directed>::count_spanning_trees(int mod) const -> int{
	static_assert(!Directed,"this Laplacian counts undirected spanning trees");
	assert(mod>=2);
	if(!n) return 0;
	int k=n-1;
	vector<vector<Weight>> a(k,vector<Weight>(k));
	for(auto e:edges)
		if(e.u!=e.v){
			if(e.u<k) ++a[e.u][e.u];
			if(e.v<k) ++a[e.v][e.v];
			if(e.u<k&&e.v<k){
				--a[e.u][e.v];
				--a[e.v][e.u];
			}
		}
	for(auto &row:a)
		for(auto &x:row) x=(x%mod+mod)%mod;
	Weight ans=1;
	for(int c=0;c<k;++c){
		int pivot=c;
		while(pivot<k&&!a[pivot][c]) ++pivot;
		if(pivot==k) return 0;
		if(pivot!=c){
			swap(a[pivot],a[c]);
			ans=mod-ans;
		}
		Weight base=a[c][c],inv=1;
		ans=ans*base%mod;
		for(int e=mod-2;e;e>>=1){
			if(e&1) inv=inv*base%mod;
			base=base*base%mod;
		}
		for(int j=c+1;j<k;++j){
			if(!a[j][c]) continue;
			Weight z=mod-a[j][c]*inv%mod;
			for(int t=c+1;t<k;++t) a[j][t]=(a[j][t]+z*a[c][t])%mod;
		}
	}
	return (int)ans;
}
