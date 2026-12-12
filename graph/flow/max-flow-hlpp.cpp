#ifndef OTOMACHI_GRAPH_FLOW_MAX_FLOW_HLPP_CPP
#define OTOMACHI_GRAPH_FLOW_MAX_FLOW_HLPP_CPP

//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/flow/max-flow-hlpp.cpp
//
//////////////////////////////////////////////////////////////////
struct Flow_Graph{
private:
	struct edge{
		int v,nxt;
		ll w;
	};

	vector<edge> e=vector<edge>(2);
	bool is_flowed=false;
	int shift=0;
	int n=0,m=1,S=0,T=0;
	ll ans=0;
	vector<int> lst{0},level{0},cur{0},pos,adj,cnt,q;
	// 同高度的活跃点组成单链表，无需分配 2n 个独立容器。
	vector<int> bucket,next;
	vector<__int128> ex;
	int hi=0;
	ll work=0;

	void add(int u,int v,ll w){
		assert(m<INT_MAX-1);
		e.push_back({v,lst[u],w});
		lst[u]=++m;
	}

	void active(int u){
		if(u==S||u==T||!ex[u]) return;
		assert(level[u]<2*n);
		next[u]=bucket[level[u]];
		bucket[level[u]]=u;
		hi=max(hi,level[u]);
	}

	void rebuild(){
		fill(bucket.begin(),bucket.end(),0);
		fill(cnt.begin(),cnt.end(),0);
		hi=0;
		for(int u=1;u<=n;u++){
			++cnt[level[u]];
			cur[u]=pos[u];
			active(u);
		}
	}

	void global(){
		fill(level.begin(),level.end(),2*n);
		level[T]=0;
		level[S]=n;
		int l=0,r=0;
		q[r++]=T;
		while(l<r){
			int u=q[l++];
			for(int i=pos[u];i<pos[u+1];i++){
				int id=adj[i],v=e[id].v;
				if(!e[id^1].w||level[v]!=2*n) continue;
				level[v]=level[u]+1;
				q[r++]=v;
			}
		}
		// 对剩余点从源点 S 反向分层，以便将多余流量退还给 S。
		l=r=0;
		q[r++]=S;
		while(l<r){
			int u=q[l++];
			for(int i=pos[u];i<pos[u+1];i++){
				int id=adj[i],v=e[id].v;
				if(!e[id^1].w||level[v]!=2*n) continue;
				level[v]=level[u]+1;
				q[r++]=v;
			}
		}
		rebuild();
		work=0;
	}

	void push(int u,int id){
		int v=e[id].v;
		ll f=(ll)min(ex[u],(__int128)e[id].w);
		bool zero=!ex[v];
		e[id].w-=f;
		e[id^1].w+=f;
		ex[u]-=f;
		ex[v]+=f;
		if(zero&&f) active(v);
	}

	void discharge(int u){
		while(ex[u]){
			int &i=cur[u];
			while(i<pos[u+1]){
				int id=adj[i];
				++work;
				if(e[id].w&&level[u]==level[e[id].v]+1){
					push(u,id);
					if(!ex[u]) return;
				}
				++i;
			}
			int old=level[u],d=2*n;
			for(int j=pos[u];j<pos[u+1];j++){
				int id=adj[j];
				++work;
				if(e[id].w) d=min(d,level[e[id].v]+1);
			}
			assert(d<2*n);
			level[u]=d;
			cur[u]=pos[u];
			++cnt[d];
			if(--cnt[old]==0&&old<n){
				for(int v=1;v<=n;v++)
					if(old<level[v]&&level[v]<n) level[v]=n+1;
				rebuild();
				return;
			}
			active(u);
			return;
		}
	}

public:
	void set(){
		shift=0;
		n=S=T=0;
		m=1;
		ans=0;
		is_flowed=false;
		e.assign(2,{0,0,0});
		lst.assign(1,0);
		level.assign(1,0);
		cur.assign(1,0);
		pos.clear();
		adj.clear();
		cnt.clear();
		q.clear();
		bucket.clear();
		next.clear();
		ex.clear();
	}

	// 建图前预留有向边空间，平行边分别计数。
	void reserve_edges(int count){
		assert(0<=count&&count<INT_MAX/2);
		e.reserve(2ULL*count+2);
	}

	// 清空流量，保留所有点、边及源汇设置。
	void reset_flow(){
		for(int i=2;i<=m;i+=2){
			e[i].w+=e[i^1].w;
			e[i^1].w=0;
		}
		ans=0;
		is_flowed=false;
	}

	// 清空图。保留已有边并增加一个点可用 new_node()。
	// 对外点号从 first 开始。内部保留 0 作哨兵，边句柄始终是 2,4,6,...。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX/2);
		set();
		shift=1-first;
		n=_n;
		lst.assign(n+1,0);
		level.assign(n+1,0);
		cur.assign(n+1,0);
	}

	void setST(int _S,int _T){
		assert(_S<INT_MAX&&_T<INT_MAX);
		_S+=shift;
		_T+=shift;
		assert(1<=min(_S,_T)&&max(_S,_T)<INT_MAX/2&&_S!=_T);
		if(S==_S&&T==_T) return;
		reset_flow();
		S=_S;
		T=_T;
		n=max({n,S,T});
		lst.resize(n+1);
		level.resize(n+1);
		cur.resize(n+1);
		is_flowed=false;
	}

	int new_node(){
		assert(n<INT_MAX/2-1);
		++n;
		lst.push_back(0);
		level.push_back(0);
		cur.push_back(0);
		is_flowed=false;
		return n-shift;
	}

	ll edge_flow(int id) const{
		assert(2<=id&&id<=m&&id%2==0);
		return e[id^1].w;
	}

	struct Edge{
		int u,v;
		ll cap,flow;
	};

	Edge get_edge(int id) const{
		assert(2<=id&&id<=m&&id%2==0);
		return {e[id^1].v-shift,e[id].v-shift,e[id].w+e[id^1].w,e[id^1].w};
	}

	// 按加边顺序返回，用 add_edge 返回的编号可查询单条边。
	vector<Edge> edges() const{
		vector<Edge> a;
		a.reserve(m/2);
		for(int id=2;id<=m;id+=2) a.push_back(get_edge(id));
		return a;
	}

	int add_edge(int u,int v,ll w){
		// 返回正向边编号。
		assert(max(u,v)<INT_MAX);
		u+=shift;
		v+=shift;
		assert(1<=min(u,v)&&max(u,v)<=n&&0<=w);
		assert(m&1);
		is_flowed=false;
		add(u,v,w);
		add(v,u,0);
		return m-1;
	}

	// 返回总流量。加边后再次调用时从原残量网络继续增广。
	// 多余流量已退回 S，可用 edge_flow(id) 查询可行流。
	// 容量和总流量须在 ll 范围内，超额流用 __int128 存储。
	ll max_flow(){
		assert(1<=min(S,T)&&max(S,T)<=n&&S!=T);
		if(is_flowed) return ans;
		pos.assign(n+2,0);
		adj.resize(m-1);
		for(int id=2;id<=m;id++) pos[e[id^1].v]++;
		partial_sum(pos.begin(),pos.end(),pos.begin());
		for(int id=2;id<=m;id++) adj[--pos[e[id^1].v]]=id;
		ex.assign(n+1,0);
		cnt.resize(2*n+1);
		q.resize(n+1);
		bucket.resize(2*n+1);
		next.resize(n+1);
		for(int i=pos[S];i<pos[S+1];i++){
			int id=adj[i],v=e[id].v;
			if(v==S) continue;
			ll f=e[id].w;
			e[id].w=0;
			e[id^1].w+=f;
			ex[S]-=f;
			ex[v]+=f;
		}
		global();
		while(true){
			while(hi>=0&&!bucket[hi]) --hi;
			if(hi<0) break;
			int u=bucket[hi];
			bucket[hi]=next[u];
			discharge(u);
			if(work>4LL*((ll)n+m)) global();
		}
		assert(ex[T]<=LLONG_MAX-ans);
		ans+=(ll)ex[T];
		is_flowed=true;
		return ans;
	}

	// 先求最大流，再返回每个点是否属于最小割的源侧。
	vector<int> min_cut(){
		max_flow();
		vector<int> vis(n+1-shift);
		int l=0,r=0;
		q[r++]=S;
		vis[S-shift]=1;
		while(l<r){
			int u=q[l++];
			for(int id=lst[u];id;id=e[id].nxt){
				int v=e[id].v;
				if(e[id].w&&!vis[v-shift]) vis[v-shift]=1,q[r++]=v;
			}
		}
		return vis;
	}
};

// graph/flow/max-flow-hlpp.cpp 结束
/////////////////////////

#endif
