#pragma once
#include "dijkstra.hpp"
#include "../topo.hpp"

// 带负边的最短路、差分约束、全源最短路、最小环与前 k 短路。
template<bool Directed>
auto Graph<Directed>::pack_paths(const vector<__int128> &dist,vector<int> parent,const vector<char> &unbounded) const
    -> Paths{
	vector<Weight> result(n);
	bool has_negative_cycle=false;
	for(int i=0;i<n;++i){
		if(unbounded[i]){
			has_negative_cycle=true;
			result[i]=NEG_INF;
			parent[i]=-1;
		} else
			result[i]=dist[i]==BIG?INF:finite(dist[i]);
	}
	return {move(result),move(parent),has_negative_cycle};
}

// O(nm)。第 n 轮仍可松弛的点与它们能到达的点，距离均为负无穷。
template<bool Directed>
auto Graph<Directed>::bellman_ford(int s) const -> Paths{
	vector<__int128> dist(n,BIG);
	vector<int> parent(n,-1),seeds;
	dist.at(s)=0;
	for(int i=0;i<n;++i){
		bool changed=false;
		for(int u=0;u<n;++u)
			if(dist[u]!=BIG)
				for(auto a:adj[u])
					if(dist[a.to]>dist[u]+a.w){
						dist[a.to]=dist[u]+a.w;
						parent[a.to]=u;
						changed=true;
						if(i==n-1) seeds.push_back(a.to);
					}
		if(!changed) break;
	}
	vector<char> unbounded(n);
	if(!seeds.empty()){
		auto reach=multi_bfs(seeds);
		for(int i=0;i<n;++i) unbounded[i]=reach[i]>=0;
	}
	return pack_paths(dist,move(parent),unbounded);
}

// 见证路径长达 n 条边时，改用 Bellman-Ford 标出所有受负环影响的点。
template<bool Directed>
auto Graph<Directed>::spfa(int s) const -> Paths{
	vector<__int128> dist(n,BIG);
	vector<int> parent(n,-1),edge_count(n);
	queue<int> pending;
	vector<char> queued(n);
	dist.at(s)=0;
	pending.push(s);
	queued[s]=true;
	while(!pending.empty()){
		int u=pending.front();
		pending.pop();
		queued[u]=false;
		for(auto a:adj[u])
			if(dist[u]+a.w<dist[a.to]){
				int v=a.to;
				dist[v]=dist[u]+a.w;
				parent[v]=u;
				edge_count[v]=edge_count[u]+1;
				if(edge_count[v]>=n) return bellman_ford(s);
				if(!queued[v]){
					queued[v]=true;
					pending.push(v);
				}
			}
	}
	return pack_paths(dist,move(parent),vector<char>(n));
}

template<bool Directed>
auto Graph<Directed>::weighted_paths(int s) const -> Paths{
	for(auto e:edges)
		if(e.w<0) return bellman_ford(s);
	return dijkstra_paths(s);
}

// 返回 s..t 的点序列，不可达或距离为负无穷时为空。
template<bool Directed>
auto Graph<Directed>::get_path(int s,int t) const -> vector<int>{
	return weighted_paths(s).path_to(t);
}

// 全源最短路 O(n^3)。负环影响到的点对标为 NEG_INF。
template<bool Directed>
auto Graph<Directed>::floyd() const -> vector<vector<Weight>>{
	// 非负权且简单路径权和不会溢出时，用无符号加法容纳两个 INF 之和。
	// 其余情形仍保留宽整数，区分负环、不可达和超出表示范围的有限路径。
	Weight bound=(INF-1)/max(1,n-1);
	if(all_of(edges.begin(),edges.end(),[bound](const Edge &e){return 0<=e.w&&e.w<=bound;})){
		vector<vector<Weight>> d(n,vector<Weight>(n,INF));
		for(int u=0;u<n;++u){
			d[u][u]=0;
			for(auto a:adj[u]) d[u][a.to]=min(d[u][a.to],a.w);
		}
		for(int k=0;k<n;++k){
			const auto &from=d[k];
			for(auto &row:d){
				unsigned long long via=row[k];
				if(via==INF||&row==&from) continue;
				for(int j=0;j<n;++j) row[j]=min<unsigned long long>(row[j],via+from[j]);
			}
		}
		return d;
	}
	vector<vector<__int128>> d(n,vector<__int128>(n,BIG));
	for(int u=0;u<n;++u){
		d[u][u]=0;
		for(auto a:adj[u]) d[u][a.to]=min(d[u][a.to],(__int128)a.w);
	}
	for(int k=0;k<n;++k)
		for(int i=0;i<n;++i)
			if(d[i][k]<BIG)
				for(int j=0;j<n;++j)
					if(d[k][j]<BIG) d[i][j]=max(-BIG,min(d[i][j],d[i][k]+d[k][j]));
	for(int k=0;k<n;++k)
		if(d[k][k]<0)
			for(int i=0;i<n;++i)
				if(d[i][k]<BIG)
					for(int j=0;j<n;++j)
						if(d[k][j]<BIG) d[i][j]=-BIG;
	vector<vector<Weight>> res(n,vector<Weight>(n));
	for(int i=0;i<n;++i)
		for(int j=0;j<n;++j) res[i][j]=d[i][j]==BIG?INF:d[i][j]==-BIG?NEG_INF:finite(d[i][j]);
	return res;
}

// 每条有向边表示 x[v] <= x[u]+w。返回任一组可行解，无解为 nullopt。
template<bool Directed>
auto Graph<Directed>::diff_constraints() const -> optional<vector<Weight>>{
	// 所有点初值为 0，等价于增加一个超级源；直接扫描原邻接表。
	vector<__int128> d(n);
	for(int i=0;i<n;++i){
		bool changed=false;
		for(int u=0;u<n;++u)
			for(auto e:adj[u]){
				if(d[e.to]<=d[u]+e.w) continue;
				d[e.to]=d[u]+e.w;
				changed=true;
			}
		if(!changed) break;
		if(i+1==n) return nullopt;
	}
	vector<Weight> h(n);
	for(int u=0;u<n;++u) h[u]=finite(d[u]);
	return h;
}

// Johnson，任意负环返回 nullopt；势能和重赋权后的有限距离也须可表示为 Weight。
template<bool Directed>
auto Graph<Directed>::johnson() const -> optional<vector<vector<Weight>>>{
	auto h=diff_constraints();
	if(!h) return nullopt;
	Graph<true> g(n);
	// 后续只读邻接表，重赋权时不再复制整张边表。
	for(int u=0;u<n;++u){
		g.adj[u].reserve(adj[u].size());
		for(auto a:adj[u]) g.adj[u].push_back({a.to,a.id,finite((__int128)a.w+(*h)[u]-(*h)[a.to])});
	}
	vector<vector<Weight>> res(n);
	for(int u=0;u<n;++u){
		res[u]=g.dijkstra(u);
		for(int v=0;v<n;++v)
			if(res[u][v]!=INF) res[u][v]=finite((__int128)res[u][v]-(*h)[u]+(*h)[v]);
	}
	return res;
}

// 取从 s 可达的全部紧边，保留原点编号。可达负环或紧边中有零权和环时返回 nullopt。
template<bool Directed>
auto Graph<Directed>::shortest_path_dag(int s) const -> optional<Graph<true>>{
	auto p=weighted_paths(s);
	if(p.negative_cycle) return nullopt;
	Graph<true> g(n);
	for(int u=0;u<n;++u)
		if(p.dist[u]!=INF)
			for(auto a:adj[u])
				if((__int128)p.dist[u]+a.w==p.dist[a.to]) g.add_edge(u,a.to,a.w);
	if(!g.is_dag()) return nullopt;
	return g;
}

// 非负权最小环。以环上最小编号 s 为起点，每个点只跑一次最短路。
// 有向图用回到 s 的弧闭环。无向图记录首边编号，两棵不同的最短路分支相遇时成环。
// 自环从 s 出发立即闭环，重边按编号区分。O(n(n+m)) 次基数堆操作。
template<bool Directed>
auto Graph<Directed>::min_cycle() const -> optional<Weight>{
	__int128 best=BIG;
	vector<Weight> dist(n);
	vector<int> first(Directed?0:n);
	for(int s=0;s<n&&best;++s){
		if(adj[s].empty()||(Directed&&!in_deg(s))) continue;
		fill(dist.begin()+s,dist.end(),INF);
		dist[s]=0;
		DistanceQueue heap;
		heap.emplace(0,s);
		while(!heap.empty()){
			auto [du,u]=heap.pop();
			if(du!=dist[u]) continue;
			if(du>=best) break;
			for(auto [v,id,w]:adj[u]){
				assert(w>=0);
				if(v<s) continue;
				if(v==s){
					if(Directed||u==s) best=min(best,(__int128)du+w);
					continue;
				}
				if constexpr(!Directed){
					int branch=u==s?id:first[u];
					if(dist[v]!=INF&&first[v]!=branch) best=min(best,(__int128)du+w+dist[v]);
					if(w>=dist[v]-du) continue;
					first[v]=branch;
				} else if(w>=dist[v]-du)
					continue;
				dist[v]=du+w;
				heap.emplace(dist[v],v);
			}
		}
	}
	if(best==BIG) return nullopt;
	return finite(best);
}

// 前 k 短游走，可重复点边，等长按条数计，s=t 含空游走。非负权，O(km) 次基数堆操作。
template<bool Directed>
auto Graph<Directed>::k_shortest_paths(int s,int t,int k) const -> vector<Weight>{
	assert(k>=0&&0<=s&&s<n&&0<=t&&t<n);
	DistanceQueue q;
	vector<int> pops(n);
	vector<Weight> ans;
	q.emplace(0,s);
	while(!q.empty()&&(int)ans.size()<k){
		auto [d,u]=q.pop();
		if(pops[u]==k) continue;
		++pops[u];
		if(u==t){
			ans.push_back(d);
			if((int)ans.size()==k) break;
		}
		for(auto a:adj[u])
			if(pops[a.to]<k){
				assert(a.w>=0);
				if(a.w<INF-d) q.emplace(d+a.w,a.to);
			}
	}
	return ans;
}
