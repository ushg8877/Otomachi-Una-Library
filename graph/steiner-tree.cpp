#ifndef OTOMACHI_GRAPH_STEINER_TREE_CPP
#define OTOMACHI_GRAPH_STEINER_TREE_CPP

//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/steiner-tree.cpp
//
//////////////////////////////////////////////////////////////////
struct Steiner_Tree{
private:
	static constexpr ll inf=LLONG_MAX;
	int base=1;
	int n=0;
	vector<vector<pair<int,ll>>> edg;

public:
	void set(){
		base=1;
		n=0;
		edg.clear();
	}

	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX);
		n=_n;
		base=first;
		edg.assign(n+base,{});
	}

	// 无向图。setN(n,0) 时点号和终端用 0..n-1，默认 1..n。边权非负且小于 LLONG_MAX。
	void add_edge(int u,int v,ll w){
		assert(base<=min(u,v)&&max(u,v)<n+base&&0<=w&&w<inf);
		edg[u].push_back({v,w});
		edg[v].push_back({u,w});
	}

	// 返回最小代价。重复终端只计一次，终端不连通则返回 -1。
	// 至多一个终端时返回 0。有限答案须小于 LLONG_MAX。
	// k 个终端的时间为 O(n·3^k + m·log(m+2)·2^k)，空间为 O(n·2^k+n+m)。
	ll solve(vector<int> s) const{
		for(int u:s) assert(base<=u&&u<n+base);
		sort(s.begin(),s.end());
		s.erase(unique(s.begin(),s.end()),s.end());
		if(s.size()<=1) return 0;
		// 固定一个终端为根，子集状态数减半。
		int rt=s.back();
		s.pop_back();
		assert(s.size()<31);
		int k=s.size(),N=1<<k;
		size_t len=(size_t)n+base;
		vector<ll> f;
		assert((size_t)N<=f.max_size()/len);
		f.assign((size_t)N*len,inf);
		for(int i=0;i<k;i++) f[(size_t)(1<<i)*len+s[i]]=0;
		vector<pair<ll,int>> q;
		q.reserve(n);
		auto cmp=[](const auto &a,const auto &b){
			return a.first>b.first;
		};
		for(int mask=1;mask<N;mask++){
			ll *d=f.data()+(size_t)mask*len;
			int rest=mask&(mask-1);
			for(int sub=rest;sub;sub=(sub-1)&rest){
				int other=mask^sub;
				const ll *a=f.data()+(size_t)sub*len, *b=f.data()+(size_t)other*len;
				for(int u=base;u<n+base;u++)
					d[u]=min<unsigned long long>(d[u],(unsigned long long)a[u]+b[u]);
			}
			q.clear();
			for(int u=base;u<n+base;u++)
				if(d[u]!=inf) q.emplace_back(d[u],u);
			if(q.empty()) return -1; // 已有终端子集不连通，整题无解。
			make_heap(q.begin(),q.end(),cmp);
			while(!q.empty()){
				auto [dd,u]=q.front();
				pop_heap(q.begin(),q.end(),cmp);
				q.pop_back();
				if(dd!=d[u]) continue;
				if(mask==N-1&&u==rt) return dd;
				for(auto [v,w]:edg[u])
					if(w<d[v]-dd){
						d[v]=dd+w;
						q.push_back({d[v],v});
						push_heap(q.begin(),q.end(),cmp);
					}
			}
		}
		return -1;
	}
};

// graph/steiner-tree.cpp 结束
/////////////////////////

#endif
