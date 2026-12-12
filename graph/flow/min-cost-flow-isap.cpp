#ifndef OTOMACHI_GRAPH_FLOW_MIN_COST_FLOW_ISAP_CPP
#define OTOMACHI_GRAPH_FLOW_MIN_COST_FLOW_ISAP_CPP

//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/flow/min-cost-flow-isap.cpp
//
//////////////////////////////////////////////////////////////////
// 输入图不能有负费用环。
struct ISAPCostFlow{
private:
	static constexpr __int128 inf=(__int128)1<<120;

	struct edge{
		int v;
		ll w,c;
	};

	vector<edge> e=vector<edge>(2);
	bool is_flowed=false;
	int shift=0;
	int n=0,m=1,S=0,T=0;
	ll ans=0,cost=0;
	vector<int> pre{0},dep,cur,q,cnt,pos,adj;
	vector<char> ok,vis;
	vector<ll> lim,rem;
	vector<__int128> h{0},dis{0};
	using Item=pair<__int128,int>;
	vector<Item> heap;

	// 初始化势能，时间 O(nm)，距离用 __int128 存储。
	void SPFA(){
		fill(h.begin(),h.end(),0);
		bool neg=false;
		for(int i=2;i<=m;i++)
			if(e[i].w&&e[i].c<0){
				neg=true;
				break;
			}
		if(!neg) return;
		vector<int> cnt(n+1);
		vector<char> inq(n+1,true);
		queue<int> q;
		for(int i=1;i<=n;i++) q.push(i);
		while(!q.empty()){
			int u=q.front();
			q.pop();
			inq[u]=false;
			for(int i=pos[u];i<pos[u+1];i++){
				int id=adj[i];
				if(!e[id].w) continue;
				int v=e[id].v;
				if(h[v]<=h[u]+e[id].c) continue;
				h[v]=h[u]+e[id].c;
				cnt[v]=cnt[u]+1;
				if(cnt[v]>=n) throw domain_error("negative cost cycle");
				if(!inq[v]) inq[v]=true,q.push(v);
			}
		}
	}

	bool Dijkstra(){
		fill(dis.begin(),dis.end(),inf);
		dis[S]=0;
		fill(vis.begin(),vis.end(),false);
		heap.clear();
		int top=0;
		q[top++]=S;
		while(top||!heap.empty()){
			int u;
			if(top)
				u=q[--top];
			else{
				pop_heap(heap.begin(),heap.end(),greater<Item>{});
				u=heap.back().second;
				heap.pop_back();
			}
			if(vis[u]) continue;
			vis[u]=true;
			__int128 d=dis[u];
			if(u==T) break;
			for(int i=pos[u];i<pos[u+1];i++){
				int id=adj[i];
				if(!e[id].w) continue;
				int v=e[id].v;
				__int128 w=e[id].c+h[u]-h[v];
				assert(w>=0);
				if(dis[v]<=d+w) continue;
				dis[v]=d+w;
				// 约化费用为零，按当前距离直接处理，无需入堆。
				if(!w)
					q[top++]=v;
				else{
					heap.emplace_back(dis[v],v);
					push_heap(heap.begin(),heap.end(),greater<Item>{});
				}
			}
		}
		if(!vis[T]) return false;
		for(int i=1;i<=n;i++) h[i]+=min(dis[i],dis[T]);
		return true;
	}

	void build(){
		pos.assign((size_t)n+2,0);
		adj.resize(m-1);
		for(int id=2;id<=m;id++) pos[e[id^1].v]++;
		partial_sum(pos.begin(),pos.end(),pos.begin());
		for(int id=2;id<=m;id++) adj[--pos[e[id^1].v]]=id;
	}

	ll augment(){
		// 反向 BFS 和断层剪枝只考虑约化费用为零的边。
		for(int id=2;id<=m;id+=2) ok[id]=ok[id^1]=(h[e[id].v]==h[e[id^1].v]+e[id].c);
		fill(dep.begin(),dep.end(),n);
		dep[T]=0;
		int l=0,r=0;
		q[r++]=T;
		while(l<r){
			int u=q[l++];
			for(int i=pos[u];i<pos[u+1];i++){
				int id=adj[i],v=e[id].v;
				if(dep[v]!=n||!ok[id]||!e[id^1].w) continue;
				dep[v]=dep[u]+1;
				q[r++]=v;
			}
		}
		if(dep[S]==n) return 0;
		fill(cnt.begin(),cnt.end(),0);
		for(int u=1;u<=n;u++) ++cnt[dep[u]];
		cur=pos;
		int u=S;
		bool stop=false;
		lim[u]=rem[u]=LLONG_MAX;
		while(true){
			if(u==T) rem[u]=0;
			int &i=cur[u];
			while(!stop&&rem[u]&&i<pos[u+1]){
				int id=adj[i],v=e[id].v;
				if(e[id].w&&ok[id]&&dep[u]==dep[v]+1) break;
				++i;
			}
			if(!stop&&rem[u]&&i==pos[u+1]){
				int d=n;
				// 通往父亲的反向边也会增加本轮向下推送的流量。
				if(u!=S&&lim[u]!=rem[u]) d=min(d,dep[e[pre[u]^1].v]+1);
				for(int j=pos[u];j<pos[u+1];j++){
					int id=adj[j];
					if(e[id].w&&ok[id]) d=min(d,dep[e[id].v]+1);
				}
				stop=(--cnt[dep[u]]==0);
				dep[u]=d;
				++cnt[d];
				cur[u]=pos[u];
				if(u==S){
					if(d==n) stop=true;
					if(!stop) continue;
				}
			} else if(!stop&&rem[u]){
				int id=adj[i],v=e[id].v;
				pre[v]=id;
				lim[v]=rem[v]=min(rem[u],e[id].w);
				u=v;
				continue;
			}
			// 因断层而提前结束时，回溯仍需更新已经推送的流量。
			ll f=lim[u]-rem[u];
			if(u==S) return f;
			int id=pre[u];
			u=e[id^1].v;
			e[id].w-=f;
			e[id^1].w+=f;
			rem[u]-=f;
			if(rem[u]) ++cur[u];
		}
	}

public:
	void set(){
		shift=0;
		n=S=T=0;
		m=1;
		ans=cost=0;
		is_flowed=false;
		e.assign(2,{});
		dep.clear();
		cur.clear();
		q.clear();
		cnt.clear();
		pos.clear();
		adj.clear();
		ok.clear();
		vis.clear();
		lim.clear();
		rem.clear();
		pre.assign(1,0);
		h.assign(1,0);
		dis.assign(1,0);
	}

	// 在 setN 之后、加边之前预留残量弧空间。
	void reserve_edges(int count){
		assert(0<=count&&count<INT_MAX/2-1);
		e.reserve(2ULL*count+4);
	}

	// 对外点号从 first 开始。内部保留 0 作哨兵，边句柄始终是 2,4,6,...。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX);
		set();
		shift=1-first;
		n=_n;
		pre.assign(n+1,0);
		h.assign(n+1,0);
		dis.assign(n+1,0);
	}

	void setST(int _S,int _T){
		assert(_S<INT_MAX&&_T<INT_MAX);
		_S+=shift;
		_T+=shift;
		assert(1<=min(_S,_T)&&max(_S,_T)<INT_MAX&&_S!=_T);
		if(S==_S&&T==_T) return;
		S=_S;
		T=_T;
		n=max({n,S,T});
		pre.resize(n+1);
		h.resize(n+1);
		dis.resize(n+1);
		is_flowed=false;
	}

	int new_node(){
		assert(n<INT_MAX-1);
		++n;
		pre.push_back(0);
		h.push_back(0);
		dis.push_back(0);
		is_flowed=false;
		return n-shift;
	}

	ll edge_flow(int id) const{
		assert(2<=id&&id<=m&&id%2==0);
		return e[id^1].w;
	}

	struct Edge{
		int u,v;
		ll cap,flow,cost;
	};

	Edge get_edge(int id) const{
		assert(2<=id&&id<=m&&id%2==0);
		return {e[id^1].v-shift,e[id].v-shift,e[id].w+e[id^1].w,e[id^1].w,e[id].c};
	}

	// 按加边顺序返回，用 add_edge 返回的编号可查询单条边。
	vector<Edge> edges() const{
		vector<Edge> a;
		a.reserve(m/2);
		for(int id=2;id<=m;id+=2) a.push_back(get_edge(id));
		return a;
	}

	int add_edge(int u,int v,ll w,ll c){
		assert(max(u,v)<INT_MAX);
		u+=shift;
		v+=shift;
		assert(1<=min(u,v)&&max(u,v)<=n&&w>=0&&c!=LLONG_MIN);
		assert(m&1);
		is_flowed=false;
		assert(m<INT_MAX-2);
		e.push_back({v,w,c});
		e.push_back({u,0,-c});
		m+=2;
		return m-1;
	}

	// 返回 {流量, 费用}，修改图后下次从头计算。
	// 允许负费用，流量和总费用须在 ll 范围内。
	// 每轮费用更新耗时 O(n²m + (n+m) log(n+m+2))，空间 O(n+m)。
	pair<ll,ll> min_cost_flow(){
		assert(1<=min(S,T)&&max(S,T)<=n&&S!=T);
		if(is_flowed) return {ans,cost};
		for(int i=2;i<=m;i+=2) e[i].w+=e[i^1].w,e[i^1].w=0;
		ans=cost=0;
		build();
		SPFA();
		dep.resize(n+1);
		cur.resize(n+1);
		q.resize(n+1);
		lim.resize(n+1);
		rem.resize(n+1);
		cnt.resize(n+1);
		ok.resize(m+1);
		vis.resize(n+1);
		while(Dijkstra()){
			ll f=augment();
			assert(f>0);
			__int128 c=h[T]-h[S];
			assert(ans<=LLONG_MAX-f);
			assert(c>=((__int128)LLONG_MIN-cost)/f&&c<=((__int128)LLONG_MAX-cost)/f);
			ans+=f;
			cost=(ll)(cost+c*f);
		}
		is_flowed=true;
		return {ans,cost};
	}
};

// 同时使用两种算法时明确写 ISAPCostFlow 或 SimplexCostFlow。
#ifndef OTOMACHI_COST_FLOW_ALIAS
#define OTOMACHI_COST_FLOW_ALIAS
using Cost_Flow_Graph=ISAPCostFlow;
#endif

#endif
