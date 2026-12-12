#ifndef OTOMACHI_TREE_HEAVY_LIGHT_DECOMPOSITION_CPP
#define OTOMACHI_TREE_HEAVY_LIGHT_DECOMPOSITION_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/heavy-light-decomposition.cpp
//
////////////////////////////////////////////////////////////////
struct HLD{
	int n=0,m=0,rt=1,tot=0,base=1;
	vector<vector<int>> edg,st;
	vector<int> in,out,siz,ff,dep,dfn,hson,top,ed;

	// 点号与 DFS 序均从 base 开始。根深度为 1，空父亲和空儿子用 base-1 表示。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		base=first;
		assert(1<=_n&&_n<INT_MAX-1);
		n=_n;
		m=tot=0;
		rt=base;
		edg.assign(n+base,{});
		st.clear();
		in.assign(n+base,0);
		out.assign(n+base,0);
		siz.assign(n+base,0);
		ff.assign(n+base,0);
		dep.assign(n+base,0);
		dfn.assign(n+base,0);
		hson.assign(n+base,0);
		top.assign(n+base,0);
		ed.assign(n+base,0);
	}

	// 换根后原有预处理失效，须重新调用 build。
	void setRt(int u){
		assert(base<=u&&u<n+base);
		rt=u;
		tot=0;
	}

	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base&&u!=v);
		edg[u].push_back(v);
		edg[v].push_back(u);
		m++;
		tot=0;
	}

	int higher(int x,int y) const{return dep[x]<dep[y]?x:y;}

	// build() 沿用当前根，默认 O(n log n) 建 ST 表，O(1) 求 LCA。
	// build(-1,false) 保持当前根并跳过 ST 表，预处理时间与空间均为 O(n)，求 LCA 耗时 O(log n)。
	void build(int root=-1,bool fast_lca=true){
		if(root>=base) setRt(root);
		assert(base<=rt&&rt<n+base&&m==n-1);
		tot=0;
		fill(ff.begin(),ff.end(),-2);
		if(base) ff[0]=0;
		ff[rt]=base-1;
		dep[rt]=1;
		fill(siz.begin(),siz.end(),1);
		if(base) siz[0]=0;
		fill(hson.begin(),hson.end(),base-1);
		vector<int> q;
		q.reserve(n);
		q.push_back(rt);
		for(int i=0;i<(int)q.size();i++){
			int u=q[i];
			for(int v:edg[u])
				if(v!=ff[u]){
					assert(ff[v]==-2);
					ff[v]=u;
					dep[v]=dep[u]+1;
					q.push_back(v);
				}
		}
		assert((int)q.size()==n);
		for(int i=n-1;i>=0;i--){
			int u=q[i],p=ff[u];
			ed[u]=hson[u]>=base?ed[hson[u]]:u;
			if(p>=base){
				siz[p]+=siz[u];
				if(hson[p]<base||siz[u]>siz[hson[p]]) hson[p]=u;
			}
		}
		q.clear();
		q.push_back(rt);
		while(!q.empty()){
			int t=q.back();
			q.pop_back();
			for(int u=t;u>=base;u=hson[u]){
				top[u]=t;
				in[u]=base+tot++;
				dfn[in[u]]=u;
				out[u]=in[u]+siz[u]-1;
				if(hson[u]<base||siz[u]==1+siz[hson[u]]) continue;
				for(int i=(int)edg[u].size()-1;i>=0;i--){
					int v=edg[u][i];
					if(v!=ff[u]&&v!=hson[u]) q.push_back(v);
				}
			}
		}
		if(!fast_lca){
			st.clear();
			return;
		}
		st.resize(__lg(n)+1);
		st[0].resize(n+base);
		for(int i=base;i<n+base;i++) st[0][i]=ff[dfn[i]];
		// 查询的左端点总在根之后，首项只作建表占位。
		if(!base) st[0][0]=rt;
		for(int k=1;k<(int)st.size();k++){
			int len=n-(1<<k)+1;
			st[k].resize(len+base);
			for(int i=base;i<len+base;i++) st[k][i]=higher(st[k-1][i],st[k-1][i+(1<<(k-1))]);
		}
	}

	// 若 in[x] < in[y]，则 DFS 序区间 (in[x],in[y]] 内深度最小的父亲即为 LCA。
	int lca(int x,int y) const{
		assert(tot==n&&base<=min(x,y)&&max(x,y)<n+base);
		if(x==y) return x;
		if(st.empty()){
			while(top[x]!=top[y]){
				if(dep[top[x]]<dep[top[y]]) swap(x,y);
				x=ff[top[x]];
			}
			return higher(x,y);
		}
		x=in[x];
		y=in[y];
		if(x>y) swap(x,y);
		int k=__lg(y-x);
		return higher(st[k][x+1],st[k][y-(1<<k)+1]);
	}

	// 返回路径边数，复杂度与 lca() 相同。
	int dist(int u,int v) const{
		int p=lca(u,v);
		return (dep[u]-dep[p])+(dep[v]-dep[p]);
	}

	// 耗时 O(log n)，要求 0<=k<dep[u]，k=0 返回 u。
	int kth_anc(int u,int k) const{
		assert(tot==n&&base<=u&&u<n+base&&0<=k&&k<dep[u]);
		int target=dep[u]-k;
		while(dep[top[u]]>target) u=ff[top[u]];
		return dfn[in[u]-(dep[u]-target)];
	}

	// 耗时 O(log n)，f(l,r) 接收 DFS 序闭区间，不区分路径方向。
	// edge=true 时将边 (ff[u],u) 存在 in[u]，跳过 LCA。
	template<typename F>
	void for_path(int x,int y,F &&f,bool edge=false) const{
		assert(tot==n&&base<=min(x,y)&&max(x,y)<n+base);
		while(top[x]!=top[y]){
			if(dep[top[x]]<dep[top[y]]) swap(x,y);
			f(in[top[x]],in[x]);
			x=ff[top[x]];
		}
		if(dep[x]>dep[y]) swap(x,y);
		if(in[x]+edge<=in[y]) f(in[x]+edge,in[y]);
	}

	// 返回的区间与 for_path 相同。子树 u 对应 [in[u],out[u]]。
	vector<array<int,2>> index_of_path(int x,int y,bool edge=false) const{
		vector<array<int,2>> ans;
		ans.reserve(2*__lg(n)+1);
		for_path(x,y,[&](int l,int r){ans.push_back({l,r});},edge);
		return ans;
	}

	void output() const{
		cerr<<"root = "<<rt<<'\n';
		for(int u=base;u<n+base;u++)
			for(int v:edg[u])
				if(u<v) cerr<<u<<' '<<v<<'\n';
		cerr<<"dfn-order: ";
		for(int i=base;i<n+base;i++) cerr<<dfn[i]<<" \n"[i==n+base-1];
		cerr<<"top: ";
		for(int i=base;i<n+base;i++) cerr<<top[i]<<" \n"[i==n+base-1];
	}
};

// tree/heavy-light-decomposition.cpp 结束
/////////////////////////
// 换根或改边后须重新调用 build。
// 路径区间不区分方向，适用于满足交换律的合并。

#endif
