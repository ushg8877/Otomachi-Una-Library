////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/centroid-tree.cpp
//
////////////////////////////////////////////////////////////////
struct CentroidTree{
	struct edge{
		int v;
		ll w;
	};

	int n=0,m=0,rt=0;
	vector<vector<edge>> edg;
	// 使用原点号，siz[u] 表示删除 u 前所在的分量大小。
	vector<int> ff,dep,siz,order;
	// 仅当 c 是 u 在点分树上的祖先时，dis[dep[c]][u] 才表示 dist(u,c)。
	vector<vector<ll>> dis;

private:
	vector<int> par,sz,q;
	vector<char> vis;

	int centroid(int u){
		q.clear();
		q.push_back(u);
		par[u]=0;
		sz[u]=-1;
		for(int i=0;i<(int)q.size();i++){
			int x=q[i];
			siz[x]=1;
			for(auto [v,w]:edg[x])
				if(v!=par[x]&&!vis[v]){
					assert(sz[v]!=-1);
					sz[v]=-1;
					par[v]=x;
					q.push_back(v);
				}
		}
		int s=q.size(),best=s,c=0;
		for(int i=s-1;i>=0;i--){
			int x=q[i],p=par[x];
			sz[x]=max(sz[x],s-siz[x]);
			if(sz[x]<best){
				best=sz[x];
				c=x;
			}
			if(p){
				siz[p]+=siz[x];
				sz[p]=max(sz[p],siz[x]);
			}
		}
		return c;
	}

public:
	// 点号 1..n，清空边和预处理结果。
	void setN(int _n){
		assert(1<=_n&&_n<INT_MAX);
		n=_n;
		m=rt=0;
		edg.assign(n+1,{});
		dis.clear();
		order.clear();
		order.reserve(n);
		ff.assign(n+1,0);
		dep.assign(n+1,0);
		siz.assign(n+1,0);
		par.assign(n+1,0);
		sz.assign(n+1,0);
		vis.assign(n+1,0);
		q.clear();
		q.reserve(n);
	}

	void add_edge(int u,int v,ll w=1){
		assert(1<=min(u,v)&&max(u,v)<=n&&u!=v&&w>=0);
		edg[u].push_back({v,w});
		edg[v].push_back({u,w});
		m++;
		rt=0;
	}

	// 迭代点分治，避免在原树上递归。
	void build(){
		assert(n>0&&m==n-1);
		rt=0;
		order.clear();
		dis.clear();
		fill(vis.begin(),vis.end(),0);
		fill(sz.begin(),sz.end(),0);
		vector<array<int,2>> a{{1,0}};
		while(!a.empty()){
			auto [u,p]=a.back();
			a.pop_back();
			int c=centroid(u);
			ff[c]=p;
			dep[c]=p?dep[p]+1:0;
			siz[c]=q.size();
			if(!p){
				assert(siz[c]==n);
				rt=c;
			}
			vis[c]=1;
			order.push_back(c);
			if(dep[c]==(int)dis.size()) dis.emplace_back(n+1);
			auto &d=dis[dep[c]];
			d[c]=0;
			if(siz[c]==1) continue;
			par[c]=0;
			q.clear();
			q.push_back(c);
			for(int i=0;i<(int)q.size();i++){
				int x=q[i];
				for(auto [v,w]:edg[x])
					if(v!=par[x]&&!vis[v]){
						assert(w<=LLONG_MAX-d[x]);
						par[v]=x;
						d[v]=d[x]+w;
						q.push_back(v);
					}
			}
			for(int i=1;i<(int)q.size()&&par[q[i]]==c;++i) a.push_back({q[i],c});
		}
		assert((int)order.size()==n);
	}

	// 通过点分树上的最近公共祖先查询距离，耗时 O(log n)。
	ll dist(int u,int v) const{
		assert(rt&&1<=min(u,v)&&max(u,v)<=n);
		int x=u,y=v;
		while(dep[x]>dep[y]) x=ff[x];
		while(dep[y]>dep[x]) y=ff[y];
		while(x!=y){
			x=ff[x];
			y=ff[y];
		}
		const auto &d=dis[dep[x]];
		assert(d[u]<=LLONG_MAX-d[v]);
		return d[u]+d[v];
	}

	// 对每个点分树祖先调用 f(c,d,b)，d=dist(u,c)。若 c=u 则 b=0，否则 ff[b]=c。
	// 分支 b 维护的是到 ff[b] 的距离。
	template<typename F>
	void for_path(int u,F &&f) const{
		assert(rt&&1<=u&&u<=n&&(int)order.size()==n);
		for(int c=u,b=0;c;b=c,c=ff[c]) f(c,dis[dep[c]][u],b);
	}
};

// tree/centroid-tree.cpp 结束
/////////////////////////
// 输入须为非负权树，距离须在 ll 范围内。
// 调用 for_path() 前须先 build()，改边后须重新构建。
