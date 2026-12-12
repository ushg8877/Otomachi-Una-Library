#ifndef OTOMACHI_GRAPH_SHORTEST_PATH_LABEL_CPP
#define OTOMACHI_GRAPH_SHORTEST_PATH_LABEL_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/shortest-path-label.cpp
//
////////////////////////////////////////////////////////////////
// 点名原样读写。Shortest_Path<int> 既可用 0..n-1，也可用 1..n，无需预设范围。
// 自定义字典可用 Shortest_Path<string,unordered_map<string,int>>。
template<typename T=string,class Dictionary=map<T,int>>
struct Shortest_Path{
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

	Dictionary id;
	vector<T> name;
	vector<vector<pair<int,ll>>> edg;
	vector<int> s,pre;
	vector<ll> d;
	bool ready=false;

	int node(const T &x){
		auto [it,added]=id.try_emplace(x,(int)name.size());
		if(!added) return it->second;
		assert(name.size()<INT_MAX);
		int u=it->second;
		name.push_back(x);
		edg.emplace_back();
		ready=false;
		return u;
	}

	void build(){
		if(ready) return;
		d.assign(name.size(),LLONG_MAX);
		pre.assign(name.size(),-1);
		DistanceQueue q;
		for(int u:s)
			if(d[u]){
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
		ready=true;
	}

public:
	// 清空图和起点。
	void set(){
		id.clear();
		name.clear();
		edg.clear();
		s.clear();
		pre.clear();
		d.clear();
		ready=false;
	}

	// 添加有向边，自动为点名分配编号，默认权值为 1。
	void add_edge(const T &u,const T &v,ll w=1){
		assert(0<=w&&w<LLONG_MAX);
		int a=node(u),b=node(v);
		edg[a].push_back({b,w});
		ready=false;
	}

	void add_bi(const T &u,const T &v,ll w=1){
		assert(0<=w&&w<LLONG_MAX);
		int a=node(u),b=node(v);
		edg[a].push_back({b,w});
		edg[b].push_back({a,w});
		ready=false;
	}

	// 保留图，改为单源搜索。
	void setS(const T &x){
		s.clear();
		s.push_back(node(x));
		ready=false;
	}

	// 保留图，改为多源搜索，各起点初始距离为 0。
	void setS(const vector<T> &a){
		s.clear();
		for(const T &x:a) s.push_back(node(x));
		ready=false;
	}

	// 复用已有距离，跳过路径还原。
	ll distance(const T &t){
		auto it=id.find(t);
		if(it==id.end()) return -1;
		build();
		ll ans=d[it->second];
		return ans==LLONG_MAX?-1:ans;
	}

	// 返回距离和完整路径，不可达时返回 {-1,{}}。
	// 图或起点变化后首次查询用 64 位基数堆，后续只需查表和输出路径。
	pair<ll,vector<T>> solve(const T &t){
		auto it=id.find(t);
		if(it==id.end()) return {-1,{}};
		build();
		int u=it->second;
		if(d[u]==LLONG_MAX) return {-1,{}};
		vector<T> path;
		for(int v=u;v!=-1;v=pre[v]) path.push_back(name[v]);
		reverse(path.begin(),path.end());
		return {d[u],move(path)};
	}

	// 第一行输出距离，第二行输出路径上的点名。不可达只输出 -1。
	void print(const T &t,ostream &out=cout){
		auto [dis,path]=solve(t);
		out<<dis<<'\n';
		if(dis<0) return;
		for(int i=0;i<(int)path.size();i++){
			if(i) out<<" -> ";
			out<<path[i];
		}
		out<<'\n';
	}
};

// graph/shortest-path-label.cpp 结束
/////////////////////////
// 边权非负，所有有限距离须小于 LLONG_MAX。

#endif
