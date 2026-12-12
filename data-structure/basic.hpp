#pragma once
// DSU d; d.setN(n); d.merge(1,2); 旧版并查集的编号为 1 到 n。
struct DSU{
	int n=0,parts=0;

	int components() const{return parts;}

	vector<int> fa,siz;

	void set(){setN(0);}

	void setN(int _n){
		assert(0<=_n&&_n<INT_MAX);
		n=parts=_n;
		fa.resize(n+1);
		iota(fa.begin(),fa.end(),0);
		siz.assign(n+1,1);
		siz[0]=0;
	}

	inline int find(int x){
		assert(1<=x&&x<=n);
		// 路径折半。已直连根时无需再写一次父指针。
		int p=fa[x];
		while(p!=fa[p]){
			x=fa[x]=fa[p];
			p=fa[x];
		}
		return p;
	}

	inline int merge(int x,int y){
		assert(1<=min(x,y)&&max(x,y)<=n);
		if(fa[x]==fa[y]) return 0;
		x=find(x),y=find(y);
		if(x==y) return 0;
		if(siz[x]<siz[y]) swap(x,y);
		siz[x]+=siz[y];
		fa[y]=x;
		--parts;
		return x;
	}

	inline bool same(int x,int y){
		assert(1<=min(x,y)&&max(x,y)<=n);
		return fa[x]==fa[y]||find(x)==find(y);
	}

	int size(int x){return siz[find(x)];}

	// 扩展 data-structure/disjoint-set.cpp
	vector<vector<int>> groups();
	// 扩展结束
};
