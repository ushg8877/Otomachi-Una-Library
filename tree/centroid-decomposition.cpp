////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/centroid-decomposition.cpp
//
////////////////////////////////////////////////////////////////
// Centroid c; c.setN(n); ...; c.DC_build([&](int center){...});
struct Centroid:HLD{
	int crt=0,cen=0,tsiz=0;
	// cfa 和 cdep 分别是点分树的父亲和深度，根 crt 的深度为 0。
	// DC_build 后 csiz[u] 表示选出 u 时的分量大小，order 为先序遍历。
	vector<int> cfa,cdep,csiz,msiz,par,order,q;
	vector<char> vis;

	void setN(int _n){
		HLD::setN(_n);
		crt=cen=tsiz=0;
		cfa.assign(n+1,0);
		cdep.assign(n+1,0);
		csiz.assign(n+1,0);
		msiz.assign(n+1,0);
		par.assign(n+1,0);
		vis.assign(n+1,0);
		order.clear();
		q.clear();
		order.reserve(n);
		q.reserve(n);
	}

	// 只有使用 lca、dist、kth_anc 或 DFS 区间时才需要预处理。
	void HLD_build(bool fast_lca=true){HLD::build(0,fast_lca);}

	// 求 u 所在分量的重心。
	int find_centroid(int u){
		q.clear();
		q.push_back(u);
		par[u]=0;
		msiz[u]=-1;
		for(int i=0;i<(int)q.size();i++){
			int x=q[i];
			csiz[x]=1;
			for(int v:edg[x])
				if(v!=par[x]&&!vis[v]){
					assert(msiz[v]!=-1);
					msiz[v]=-1;
					par[v]=x;
					q.push_back(v);
				}
		}
		tsiz=q.size();
		cen=0;
		msiz[0]=tsiz;
		for(int i=tsiz-1;i>=0;i--){
			int x=q[i],p=par[x];
			msiz[x]=max(msiz[x],tsiz-csiz[x]);
			if(msiz[x]<msiz[cen]) cen=x;
			if(p){
				csiz[p]+=csiz[x];
				msiz[p]=max(msiz[p],csiz[x]);
			}
		}
		// 进入回调时，对每个未删除的邻点 v，csiz[v] 是对应分支的大小。
		if(par[cen]) csiz[par[cen]]=tsiz-csiz[cen];
		csiz[cen]=tsiz;
		return cen;
	}

	// 遍历未删除的分支，回调 f(x,p,d) 中 d 为 x 到 u 的边数。
	// 点分治时调用 get(v,centroid,f)，此时 d+1 为到重心的距离。
	template<typename F>
	void get(int u,int fa,F &&f) const{
		assert(1<=u&&u<=n&&!vis[u]);
		vector<array<int,3>> a;
		if(fa==cen&&vis[fa]) a.reserve(csiz[u]);
		a.push_back({u,fa,0});
		for(int i=0;i<(int)a.size();i++){
			auto [x,p,d]=a[i];
			f(x,p,d);
			for(int v:edg[x])
				if(v!=p&&!vis[v]) a.push_back({v,x,d+1});
		}
	}

	// 除回调外耗时 O(n log n)，无需预先做重链剖分。
	// 在处理子分量前调用 f(u)，此时 vis[u]=1，未删除的分支上 vis=0。
	template<typename F>
	void DC_build(F &&f){
		assert(1<=rt&&rt<=n&&m==n-1);
		fill(vis.begin(),vis.end(),0);
		fill(msiz.begin(),msiz.end(),0);
		order.clear();
		crt=0;
		vector<array<int,2>> a{{rt,0}};
		while(!a.empty()){
			auto [x,p]=a.back();
			a.pop_back();
			int u=find_centroid(x);
			if(!p){
				assert(tsiz==n);
				crt=u;
			}
			cfa[u]=p;
			cdep[u]=p?cdep[p]+1:0;
			vis[u]=1;
			order.push_back(u);
			f(u);
			if(tsiz==1) continue;
			for(int v:edg[u])
				if(!vis[v]) a.push_back({v,u});
		}
		assert((int)order.size()==n);
	}

	// 只建点分树。额外的操作可放在带回调的重载中。
	void DC_build(){
		DC_build([](int){});
	}
};

// tree/centroid-decomposition.cpp 结束
/////////////////////////
// 需先粘贴 tree/heavy-light-decomposition.cpp。
