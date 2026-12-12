//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/01-bfs.cpp
//
//////////////////////////////////////////////////////////////////
struct BFS01{
private:
	int vl=1,vr=0;
	vector<int> sources;
	mutable vector<int> pre;
	vector<vector<unsigned>> edg{{}};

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

	void add_edge(int u,int v,int w){
		assert(w==0||w==1);
		edg[id(u)].push_back(2u*id(v)+w);
		pre.clear();
	}

	void add_bi(int u,int v,int w){
		add_edge(u,v,w);
		add_edge(v,u,w);
	}

	// d[id(v)] 为最近起点到 v 的距离，不可达记为 -1。时间 O(n+m)。
	vector<int> solve() const{
		pre.assign(edg.size(),0);
		vector<int> d(edg.size(),-1);
		// 本层新发现的零权边优先扩展，下一层按发现顺序处理。
		vector<int> layer,next,zero;
		layer.reserve(sources.size());
		for(int u:sources)
			if(!pre[u]){
				pre[u]=-1;
				d[u]=0;
				layer.push_back(u);
			}
		for(int dd=0;!layer.empty();++dd){
			size_t head=0;
			while(head<layer.size()||!zero.empty()){
				int u;
				if(!zero.empty()){
					u=zero.back();
					zero.pop_back();
				} else{
					u=layer[head++];
					if(dd!=d[u]) continue;
				}
				for(unsigned e:edg[u]){
					int v=e>>1,w=e&1;
					if(d[v]!=-1&&d[v]<=dd+w) continue;
					d[v]=dd+w;
					pre[v]=u;
					(w?next:zero).push_back(v);
				}
			}
			layer.swap(next);
			next.clear();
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

// graph/01-bfs.cpp 结束
/////////////////////////
