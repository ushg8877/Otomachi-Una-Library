#pragma once
#include "../connectivity/bipartite.hpp"

// 二分图匹配、最小点覆盖、最大独立集与带权完美匹配。
// 匹配返回 mate，未匹配点为 -1。二分图接口在输入含奇环时抛出 invalid_argument。
// color 由每个连通块的任意一个点开始二染色。
template<bool Directed>
auto Graph<Directed>::matching_colors() const -> vector<int>{
	static_assert(!Directed,"matching requires an undirected graph");
	auto color=get_bipartite_color();
	if(n&&color.empty()) throw invalid_argument("graph is not bipartite");
	return color;
}

// Hopcroft-Karp，O((n+m)sqrt(n))。只把左部点压入显式栈。
template<bool Directed>
auto Graph<Directed>::bipartite_matching() const -> vector<int>{
	return match_by_color(matching_colors());
}

// BFS 只给左部点分层。栈内相邻两点由一条非匹配边和一条匹配边相连。
// 沿最短增广路回退时，旧匹配点就是上一层要接入的右部点。
template<bool Directed>
auto Graph<Directed>::match_by_color(const vector<int> &color) const -> vector<int>{
	vector<int> mate(n,-1),level(n),cur(n),q,path;
	q.reserve(n);
	for(int u=0;u<n;++u)
		if(!color[u]){
			for(auto e:adj[u])
				if(mate[e.to]<0){
					mate[u]=e.to;
					mate[e.to]=u;
					break;
				}
		}
	for(;;){
		fill(level.begin(),level.end(),-1);
		fill(cur.begin(),cur.end(),0);
		q.clear();
		for(int u=0;u<n;++u)
			if(!color[u]&&mate[u]<0){
				level[u]=0;
				q.push_back(u);
			}
		size_t roots=q.size();
		int shortest=INT_MAX;
		for(size_t i=0;i<q.size();++i){
			int u=q[i];
			if(level[u]>=shortest) break;
			for(auto e:adj[u]){
				int w=mate[e.to];
				if(w<0)
					shortest=level[u]+1;
				else if(level[w]<0){
					level[w]=level[u]+1;
					q.push_back(w);
				}
			}
		}
		if(shortest==INT_MAX) return mate;
		for(size_t i=0;i<roots;++i){
			int root=q[i];
			path.push_back(root);
			while(!path.empty()){
				int u=path.back();
				if(cur[u]==(int)adj[u].size()){
					level[u]=-1;
					path.pop_back();
					continue;
				}
				int v=adj[u][cur[u]++].to,w=mate[v];
				if(w>=0){
					if(level[w]==level[u]+1&&level[w]<shortest) path.push_back(w);
				} else if(level[u]+1==shortest){
					while(!path.empty()){
						int x=path.back();
						path.pop_back();
						int old=mate[x];
						mate[x]=v;
						mate[v]=x;
						level[x]=-1;
						v=old;
					}
				}
			}
		}
	}
}

// 最小点覆盖与最大独立集均返回点编号列表。
template<bool Directed>
auto Graph<Directed>::bipartite_min_vertex_cover() const -> vector<int>{
	auto color=matching_colors(),mate=match_by_color(color);
	vector<int> q,cover;
	q.reserve(n);
	vector<char> seen(n);
	for(int u=0;u<n;++u)
		if(!color[u]&&mate[u]<0) seen[u]=true,q.push_back(u);
	for(size_t i=0;i<q.size();++i){
		int u=q[i];
		for(auto a:adj[u]){
			int v=a.to;
			if((mate[u]==v)!=bool(color[u])||seen[v]) continue;
			seen[v]=true;
			q.push_back(v);
		}
	}
	for(int u=0;u<n;++u)
		if(bool(color[u])==bool(seen[u])) cover.push_back(u);
	return cover;
}

template<bool Directed>
auto Graph<Directed>::bipartite_max_independent_set() const -> vector<int>{
	vector<char> used(n);
	vector<int> ans;
	for(int u:bipartite_min_vertex_cover()) used[u]=true;
	for(int u=0;u<n;++u)
		if(!used[u]) ans.push_back(u);
	return ans;
}

// KM / Hungarian；缺边和负权均可，无完美匹配返回 nullopt。O(n^3)。
template<bool Directed>
auto Graph<Directed>::km_matching() const -> optional<pair<FlowCost,vector<int>>>{
	auto color=matching_colors();
	vector<int> left,right;
	for(int u=0;u<n;++u) (color[u]?right:left).push_back(u);
	if(left.size()!=right.size()) return nullopt;
	const FlowCost big=FlowCost(1)<<120;
	int k=(int)left.size();
	vector<int> pos(n);
	for(int i=1;i<=k;++i) pos[right[i-1]]=i;
	vector<vector<FlowCost>> a(k+1,vector<FlowCost>(k+1,big));
	for(int i=1;i<=k;++i)
		for(auto e:adj[left[i-1]]) a[i][pos[e.to]]=min(a[i][pos[e.to]],-FlowCost(e.w));
	vector<FlowCost> u(k+1),v(k+1);
	vector<int> p(k+1),way(k+1);
	vector<FlowCost> slack(k+1);
	vector<char> used(k+1);
	for(int i=1;i<=k;++i){
		fill(slack.begin(),slack.end(),big);
		fill(used.begin(),used.end(),false);
		int col=0;
		p[0]=i;
		do{
			int row=p[col],next=-1;
			FlowCost delta=big;
			used[col]=true;
			for(int j=1;j<=k;++j)
				if(!used[j]){
					if(a[row][j]!=big){
						FlowCost reduced=a[row][j]-u[row]-v[j];
						if(reduced<slack[j]) slack[j]=reduced,way[j]=col;
					}
					if(slack[j]<delta) delta=slack[j],next=j;
				}
			if(next==-1) return nullopt;
			for(int j=0;j<=k;++j){
				if(used[j])
					u[p[j]]+=delta,v[j]-=delta;
				else if(slack[j]!=big)
					slack[j]-=delta;
			}
			col=next;
		} while(p[col]);
		do{
			int last=way[col];
			p[col]=p[last];
			col=last;
		} while(col);
	}
	vector<int> mate(n,-1);
	FlowCost weight=0;
	for(int j=1;j<=k;++j){
		int x=left[p[j]-1],y=right[j-1];
		mate[x]=y;
		mate[y]=x;
		weight-=a[p[j]][j];
	}
	return pair<FlowCost,vector<int>>{weight,move(mate)};
}
