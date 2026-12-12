// 已内嵌 data-structure/disjoint-set.cpp

#ifndef OTOMACHI_DATA_STRUCTURE_DISJOINT_SET_CPP
#define OTOMACHI_DATA_STRUCTURE_DISJOINT_SET_CPP

// DSU d; d.setN(n,0); d.merge(0,1); 省略第二项时编号为 1 到 n。
struct DSU{
	int n=0,parts=0;

	int components() const{return parts;}

	int first=1;
	vector<int> fa,siz;

	void set(){setN(0,first);}

	void setN(int _n,int base=1){
		assert(base==0||base==1);
		first=base;
		assert(0<=_n&&_n<INT_MAX);
		n=parts=_n;
		fa.resize(n+first);
		iota(fa.begin(),fa.end(),0);
		siz.assign(n+first,1);
		if(first) siz[0]=0;
	}

	inline int find(int x){
		assert(first<=x&&x<n+first);
		// 路径折半。已直连根时无需再写一次父指针。
		int p=fa[x];
		while(p!=fa[p]){
			x=fa[x]=fa[p];
			p=fa[x];
		}
		return p;
	}

	// 成功返回新代表元；已连通返回 first-1（从 0 编号时为 -1）。
	inline int merge(int x,int y){
		assert(first<=min(x,y)&&max(x,y)<n+first);
		if(fa[x]==fa[y]) return first-1;
		x=find(x),y=find(y);
		if(x==y) return first-1;
		if(siz[x]<siz[y]) swap(x,y);
		siz[x]+=siz[y];
		fa[y]=x;
		--parts;
		return x;
	}

	inline bool same(int x,int y){
		assert(first<=min(x,y)&&max(x,y)<n+first);
		return fa[x]==fa[y]||find(x)==find(y);
	}

	int size(int x){return siz[find(x)];}

	// 返回所有连通块，块内顶点升序排列，耗时 O(n α(n))。
	vector<vector<int>> groups(){
		vector<int> id(n+first,-1);
		vector<vector<int>> ans;
		ans.reserve(parts);
		for(int i=first;i<n+first;i++)
			if(fa[i]==i){
				id[i]=ans.size();
				ans.push_back({});
				ans.back().reserve(siz[i]);
			}
		for(int i=first;i<n+first;i++) ans[id[find(i)]].push_back(i);
		return ans;
	}
};

#endif

#ifndef OTOMACHI_DATA_STRUCTURE_BASIC_HPP
#define OTOMACHI_DATA_STRUCTURE_BASIC_HPP

#endif
