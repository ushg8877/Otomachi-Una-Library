#pragma once
#include "../basic.hpp"

// 有向图的上下界流和费用流。按原始边号传入费用和下界，每次从头求解，费用用 __int128。
// 相邻两个弧编号互为反向，推流时只改这一对弧，二者的容量和保持不变。
template<bool Directed>
struct Graph<Directed>::Residual{
	struct RArc{
		int to;
		long long cap;
		FlowCost cost;
	};

	vector<RArc> a;
	vector<vector<int>> out;

	explicit Residual(int n):out(n){}

	int add(int u,int v,long long cap,FlowCost cost=0){
		assert(cap>=0);
		int id=(int)a.size();
		out[u].push_back(id);
		a.push_back({v,cap,cost});
		out[v].push_back(id+1);
		a.push_back({u,0,-cost});
		return id;
	}

	void push(int id,long long f){
		a[id].cap-=f;
		a[id^1].cap+=f;
	}

	vector<char> reachable(int s) const{
		vector<char> seen(out.size());
		vector<int> q{s};
		seen[s]=true;
		for(size_t i=0;i<q.size();++i)
			for(int id:out[q[i]]){
				int v=a[id].to;
				if(a[id].cap&&!seen[v]) seen[v]=true,q.push_back(v);
			}
		return seen;
	}

	// 非递归 Dinic，O(V^2 E)。
	long long dinic(int s,int t,long long limit=LLONG_MAX){
		assert(s!=t&&limit>=0);
		long long total=0;
		vector<int> level(out.size()),cur(out.size()),q,path;
		q.reserve(out.size());
		while(total<limit){
			fill(level.begin(),level.end(),-1);
			fill(cur.begin(),cur.end(),0);
			q.clear();
			q.push_back(s);
			level[s]=0;
			for(size_t i=0;i<q.size()&&level[t]<0;++i){
				int u=q[i];
				for(int id:out[u]){
					int v=a[id].to;
					if(!a[id].cap||level[v]>=0) continue;
					level[v]=level[u]+1;
					if(v==t) break;
					q.push_back(v);
				}
			}
			if(level[t]<0) break;
			int u=s;
			path.clear();
			while(total<limit){
				if(u==t){
					long long f=limit-total;
					for(int id:path) f=min(f,a[id].cap);
					int cut=path.size();
					for(int i=0;i<(int)path.size();++i){
						int id=path[i];
						push(id,f);
						if(!a[id].cap) cut=min(cut,i);
					}
					total+=f;
					if(total==limit) return total;
					// 只退回第一条饱和边的起点，其前缀还能继续增广。
					u=a[path[cut]^1].to;
					++cur[u];
					path.resize(cut);
					continue;
				}
				int &i=cur[u];
				while(i<(int)out[u].size()){
					int id=out[u][i];
					if(a[id].cap&&level[a[id].to]==level[u]+1) break;
					++i;
				}
				if(i==(int)out[u].size()){
					level[u]=-1;
					if(u==s) break;
					u=a[path.back()^1].to;
					++cur[u];
					path.pop_back();
				} else{
					int id=out[u][i];
					path.push_back(id);
					u=a[id].to;
				}
			}
		}
		return total;
	}

	// h 使所有残量边的约化费用非负。每次增广 O((V+E) log V)。
	vector<pair<long long,FlowCost>> slope(int s,int t,long long limit,vector<FlowCost> &h,FlowCost initial=0){
		const FlowCost big=FlowCost(1)<<120;
		vector<pair<long long,FlowCost>> curve{{0,initial}};
		FlowCost last_marginal=-big;
		vector<FlowCost> dist(out.size());
		vector<int> prev_edge(out.size()),same;
		using Item=pair<FlowCost,int>;
		vector<Item> heap;
		greater<Item> cmp;
		while(curve.back().first<limit){
			fill(dist.begin(),dist.end(),big);
			dist[s]=0;
			heap.clear();
			same.assign(1,s);
			while(!same.empty()||!heap.empty()){
				int u;
				if(!same.empty()){
					u=same.back();
					same.pop_back();
				} else{
					pop_heap(heap.begin(),heap.end(),cmp);
					auto [key,vertex]=heap.back();
					heap.pop_back();
					u=vertex;
					if(key!=dist[u]) continue;
				}
				if(u==t) break;
				for(int id:out[u])
					if(a[id].cap){
						int v=a[id].to;
						FlowCost candidate=dist[u]+a[id].cost+h[u]-h[v];
						if(candidate>=dist[v]) continue;
						dist[v]=candidate;
						prev_edge[v]=id;
						// 约化费用为零的弧可直接延伸当前最短路。
						if(candidate==dist[u])
							same.push_back(v);
						else{
							heap.emplace_back(candidate,v);
							push_heap(heap.begin(),heap.end(),cmp);
						}
					}
			}
			if(dist[t]==big) break;
			for(size_t i=0;i<h.size();++i) h[i]+=min(dist[i],dist[t]);
			auto [value,cost]=curve.back();
			long long f=limit-value;
			for(int v=t;v!=s;v=a[prev_edge[v]^1].to) f=min(f,a[prev_edge[v]].cap);
			for(int v=t;v!=s;v=a[prev_edge[v]^1].to) push(prev_edge[v],f);
			FlowCost marginal=h[t]-h[s];
			if(marginal==last_marginal) curve.pop_back();
			curve.push_back({value+f,cost+f*marginal});
			last_marginal=marginal;
		}
		return curve;
	}
};

template<bool Directed>
auto Graph<Directed>::capacity_network() const -> Residual{
	Residual r(n);
	r.a.reserve(edges.size()*(Directed?2:4));
	for(int u=0;u<n;++u) r.out[u].reserve(Directed?size_t(deg(u)):2*adj[u].size());
	for(auto e:edges){
		r.add(e.u,e.v,e.w);
		if constexpr(!Directed) r.add(e.v,e.u,e.w);
	}
	return r;
}

template<bool Directed>
struct Graph<Directed>::BoundedFlow{
	long long value;
	FlowCost cost;
	vector<long long> flow;
};

// 负费用边先取上界。超源汇补足结点供需时，初始残量费用非负。
// sign=1/-1 求非负 s-t 流的最大/最小值，0 求可行环流。
template<bool Directed>
auto Graph<Directed>::solve_bounds(const vector<long long> &lower,const vector<long long> &cost,int s,int t,
    int sign) const -> optional<BoundedFlow>{
	static_assert(Directed,"bounds require a directed graph");
	assert(edges.size()==lower.size()&&(cost.empty()||edges.size()==cost.size()));
	if(sign) check_flow_st(s,t);
	Residual r(n+2);
	r.a.reserve(2*edges.size());
	for(int u=0;u<n;++u) r.out[u].reserve(size_t(deg(u))+1);
	vector<long long> balance(n);
	FlowCost basecost=0;
	for(int i=0;i<(int)edges.size();++i){
		auto e=edges[i];
		long long lo=lower[i],c=cost.empty()?0:cost[i];
		assert(0<=lo&&lo<=e.w);
		int id=r.add(e.u,e.v,e.w-lo,c);
		long long f=lo;
		if(c<0) r.push(id,e.w-lo),f=e.w;
		balance[e.u]-=f;
		balance[e.v]+=f;
		basecost+=FlowCost(f)*c;
	}
	int return_edge=sign?r.add(t,s,LLONG_MAX):-1;
	long long demand=0;
	for(int v=0;v<n;++v){
		if(balance[v]>0) r.add(n,v,balance[v]),demand+=balance[v];
		if(balance[v]<0) r.add(v,n+1,-balance[v]);
	}
	if(cost.empty()){
		if(r.dinic(n,n+1,demand)!=demand) return nullopt;
	} else{
		vector<FlowCost> h(n+2);
		auto res=r.slope(n,n+1,demand,h,basecost).back();
		if(res.first!=demand) return nullopt;
		basecost=res.second;
	}
	long long f=0;
	if(sign){
		// 超源、超汇与 t→s 的辅助边已经完成平衡，删去它们后只在原图上增广。
		f=r.a[return_edge^1].cap;
		for(int id=return_edge;id<(int)r.a.size();++id) r.a[id].cap=0;
		f+=sign>0?r.dinic(s,t,LLONG_MAX-f):-r.dinic(t,s,f);
	}
	vector<long long> edge_flow=lower;
	for(int i=0;i<(int)edge_flow.size();++i) edge_flow[i]+=r.a[2*i+1].cap;
	return BoundedFlow{f,basecost,std::move(edge_flow)};
}

template<bool Directed>
auto Graph<Directed>::bounded_feasible_flow(const vector<long long> &lower) const -> optional<BoundedFlow>{
	return solve_bounds(lower,{},-1,-1,0);
}

template<bool Directed>
auto Graph<Directed>::bounded_max_flow(int s,int t,const vector<long long> &lower) const -> optional<BoundedFlow>{
	return solve_bounds(lower,{},s,t,1);
}

template<bool Directed>
auto Graph<Directed>::bounded_min_flow(int s,int t,const vector<long long> &lower) const -> optional<BoundedFlow>{
	return solve_bounds(lower,{},s,t,-1);
}

template<bool Directed>
auto Graph<Directed>::bounded_mcmf(const vector<long long> &lower,const vector<long long> &cost) const
    -> optional<BoundedFlow>{
	return solve_bounds(lower,cost,-1,-1,0);
}

// 允许负费用环。曲线从 (0, 最小费用环流的费用) 起；同一边际费用合并一段。
template<bool Directed>
auto Graph<Directed>::min_cost_slope(int s,int t,const vector<long long> &cost,long long limit) const
    -> vector<pair<long long,FlowCost>>{
	static_assert(Directed,"cost flow requires a directed graph");
	check_flow_st(s,t);
	assert(edges.size()==cost.size()&&limit>=0);
	// 先优化流量为 0 的环流，再在其残量网络上用势能增广。
	// 非负费用时零流已经最优，可以直接从空残量流开始。
	if(none_of(cost.begin(),cost.end(),[](long long c){return c<0;})){
		Residual network(n);
		network.a.reserve(2*edges.size());
		for(int u=0;u<n;++u) network.out[u].reserve(deg(u));
		for(int i=0;i<(int)edges.size();++i){
			auto e=edges[i];
			network.add(e.u,e.v,e.w,cost[i]);
		}
		vector<FlowCost> potential(n);
		return network.slope(s,t,limit,potential);
	}
	auto initial=bounded_mcmf(vector<long long>(edges.size()),cost).value();
	Residual r(n);
	r.a.reserve(2*edges.size());
	for(int u=0;u<n;++u) r.out[u].reserve(deg(u));
	for(int i=0;i<(int)edges.size();++i){
		auto e=edges[i];
		int id=r.add(e.u,e.v,e.w,cost[i]);
		r.push(id,initial.flow[i]);
	}
	vector<FlowCost> h(n);
	for(int k=1;k<n;++k){
		bool changed=false;
		for(int u=0;u<n;++u)
			for(int id:r.out[u]){
				auto e=r.a[id];
				if(e.cap&&h[e.to]>h[u]+e.cost) h[e.to]=h[u]+e.cost,changed=true;
			}
		if(!changed) break;
	}
	return r.slope(s,t,limit,h,initial.cost);
}

template<bool Directed>
auto Graph<Directed>::min_cost_max_flow(int s,int t,const vector<long long> &cost,long long limit) const
    -> pair<long long,FlowCost>{
	return min_cost_slope(s,t,cost,limit).back();
}
