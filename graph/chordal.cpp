#ifndef OTOMACHI_GRAPH_CHORDAL_CPP
#define OTOMACHI_GRAPH_CHORDAL_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/chordal.cpp
//
////////////////////////////////////////////////////////////////
struct Chordal{
	int base=1;
	int n=0;
	vector<vector<int>> edg;
	vector<int> peo,rk;

	void set(){
		base=1;
		n=0;
		edg.clear();
		peo.clear();
		rk.clear();
	}

	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX);
		set();
		n=_n;
		base=first;
		edg.resize(n+base);
	}

	// 无向图。点号从 base 开始，默认 1。忽略自环，合并重边。
	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base);
		if(u!=v) edg[u].push_back(v),edg[v].push_back(u);
	}

	// 时间 O(n+m)。成功时得到消除序列 peo 和从 base 开始的排名 rk，失败则清空两者。
	bool solve(){
		vector<int> vis(n+base,-1),cnt(n+base);
		vector<vector<int>> bucket(n+1);
		vector<int> son(n+base,-1),nxt(n+base,-1);
		bucket[0].reserve(n);
		for(int u=base;u<n+base;u++){
			int k=0;
			for(int v:edg[u])
				if(vis[v]!=u) vis[v]=u,edg[u][k++]=v;
			edg[u].resize(k);
			bucket[0].push_back(u);
		}
		peo.resize(n);
		rk.assign(n+base,base-1);
		int mx=0;
		for(int i=n;i>=1;i--){
			while(true){
				while(bucket[mx].empty()) mx--;
				int u=bucket[mx].back();
				bucket[mx].pop_back();
				if(rk[u]>=base||cnt[u]!=mx) continue;
				peo[i-1]=u;
				rk[u]=i-1+base;
				for(int v:edg[u])
					if(rk[v]<base){
						bucket[++cnt[v]].push_back(v);
						mx=max(mx,cnt[v]);
					}
				break;
			}
		}
		for(int u=base;u<n+base;u++){
			int p=-1;
			for(int v:edg[u])
				if(rk[v]>rk[u]&&(p<0||rk[v]<rk[p])) p=v;
			if(p>=0) nxt[u]=son[p],son[p]=u;
		}
		fill(vis.begin(),vis.end(),-1);
		for(int p=base;p<n+base;p++){
			for(int v:edg[p]) vis[v]=p;
			for(int u=son[p];u>=0;u=nxt[u])
				for(int v:edg[u])
					if(v!=p&&rk[v]>rk[u]&&vis[v]!=p){
						peo.clear();
						rk.clear();
						return false;
					}
		}
		return true;
	}

	// solve() 成功后按逆消除序贪心染色，O(n+m)。颜色编号从 1 到最小染色数。
	vector<int> coloring() const{
		assert((int)peo.size()==n);
		vector<int> color(n+base),used(n+1,-1);
		for(auto it=peo.rbegin();it!=peo.rend();++it){
			int u=*it;
			for(int v:edg[u]) used[color[v]]=u;
			int c=1;
			while(used[c]==u) ++c;
			color[u]=c;
		}
		return color;
	}
};

// graph/chordal.cpp 结束
/////////////////////////

#endif
