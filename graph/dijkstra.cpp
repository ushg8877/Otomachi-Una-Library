//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/dijkstra.cpp
//
//////////////////////////////////////////////////////////////////
struct Dijkstra{
private:
	// 单调非负整数键，按与上次取出值最高的不同位分桶。
	// 只要 0 号桶非空即可直接取最小值，否则仅重分第一个非空桶。
	struct DistanceQueue{
		using Item=pair<ll,int>;
		array<vector<Item>,64> bucket;
		unsigned long long mask=0;
		ll last=0;

		bool empty() const{return mask==0;}

		void emplace(ll d,int u){
			unsigned long long x=d^last;
			int i=x?64-__builtin_clzll(x):0;
			mask|=1ULL<<i;
			bucket[i].emplace_back(d,u);
		}

		Item pop(){
			if(!(mask&1)){
				int i=__builtin_ctzll(mask);
				auto &b=bucket[i];
				last=b.front().first;
				for(auto [d,u]:b) last=min(last,d);
				mask^=1ULL<<i;
				for(auto [d,u]:b) emplace(d,u);
				b.clear();
			}
			Item item=bucket[0].back();
			bucket[0].pop_back();
			if(bucket[0].empty()) mask^=1;
			return item;
		}
	};

	int vl=1,vr=0;
	vector<int> sources;
	mutable vector<int> pre;
	vector<vector<pair<int,ll>>> edg{{}};

public:
	void setRange(int l,int r){
		auto n=1LL+r-l;
		assert(0<=n&&n<INT_MAX);
		vl=l;
		vr=r;
		sources.clear();
		edg.assign(n+1,{});
		pre.clear();
	}

	void setN(int n){setRange(1,n);}

	int id(int x) const{
		assert(vl<=x&&x<=vr);
		return x-vl+1;
	}

	void setS(int x){
		int u=id(x);
		if(sources.size()==1&&sources[0]==u) return;
		sources.assign(1,u);
		pre.clear();
	}

	// 多源最短路，允许重复起点。path(t) 返回从最近起点出发的一条最短路。
	void setS(const vector<int> &start){
		sources.clear();
		sources.reserve(start.size());
		for(int x:start) sources.push_back(id(x));
		pre.clear();
	}

	int new_node(){
		assert(vr<INT_MAX&&edg.size()<INT_MAX);
		edg.emplace_back();
		pre.clear();
		return ++vr;
	}

	void add_edge(int u,int v,ll w){
		assert(0<=w);
		edg[id(u)].push_back({id(v),w});
		pre.clear();
	}

	void add_bi(int u,int v,ll w){
		add_edge(u,v,w);
		add_edge(v,u,w);
	}

	// d[id(v)] 为最近起点到 v 的距离，不可达记为 1e18。
	vector<ll> solve() const{
		pre.assign(edg.size(),0);
		DistanceQueue q;
		vector<ll> d(edg.size(),1000000000000000000LL);
		for(int u:sources)
			if(!pre[u]){
				pre[u]=-1;
				d[u]=0;
				q.emplace(0,u);
			}
		while(!q.empty()){
			auto [dd,u]=q.pop();
			if(dd!=d[u]) continue;
			for(auto [v,w]:edg[u])
				if(w<d[v]-dd){
					d[v]=dd+w;
					pre[v]=u;
					q.emplace(d[v],v);
				}
		}
		return d;
	}

	// 复用上次搜索，返回起点到 t 的点序列，不可达返回空序列。
	vector<int> path(int t) const{
		t=id(t);
		if(pre.empty()) solve();
		if(!pre[t]) return {};
		vector<int> a;
		for(int u=t;u>0;u=pre[u]) a.push_back(vl+(u-1));
		reverse(a.begin(),a.end());
		return a;
	}
};

// graph/dijkstra.cpp 结束
/////////////////////////
// 边权非负，所有有限距离须小于 1e18。
