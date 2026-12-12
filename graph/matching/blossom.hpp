#pragma once
#include "../basic.hpp"

// 一般图最大匹配与带权匹配。
// Edmonds 带花树，同库 graph/matching/general.cpp 的缩花与增广。O(nm+n^3)。
template<bool Directed>
auto Graph<Directed>::general_matching() const -> vector<int>{
	static_assert(!Directed,"matching requires an undirected graph");
	vector<int> mate(n,-1),pre(n),base(n);
	// 先贪心取得一个极大匹配，仅对剩余的点搜索增广路。
	for(int u=0;u<n;++u)
		if(mate[u]<0)
			for(auto e:adj[u])
				if(u!=e.to&&mate[e.to]<0){
					mate[u]=e.to;
					mate[e.to]=u;
					break;
				}
	vector<char> seen(n),ancestor(n),blossom(n);
	vector<int> q;
	q.reserve(n);
	for(int root=0;root<n;++root)
		if(mate[root]==-1&&!adj[root].empty()){
			iota(base.begin(),base.end(),0);
			fill(pre.begin(),pre.end(),-1);
			fill(seen.begin(),seen.end(),false);
			q.assign(1,root);
			seen[root]=true;
			bool found=false;
			for(size_t i=0;i<q.size()&&!found;++i){
				int u=q[i];
				for(auto a:adj[u]){
					int v=a.to;
					if(base[u]==base[v]||mate[u]==v) continue;
					if(v==root||(mate[v]>=0&&pre[mate[v]]>=0)){
						fill(ancestor.begin(),ancestor.end(),false);
						fill(blossom.begin(),blossom.end(),false);
						int p=base[u];
						for(;;){
							ancestor[p]=true;
							if(mate[p]<0) break;
							p=base[pre[mate[p]]];
						}
						p=base[v];
						while(!ancestor[p]) p=base[pre[mate[p]]];
						auto mark=[&](int x,int via){
							while(base[x]!=p){
								blossom[base[x]]=blossom[base[mate[x]]]=true;
								pre[x]=via;
								via=mate[x];
								x=pre[via];
							}
						};
						mark(u,v);
						mark(v,u);
						for(int x=0;x<n;++x)
							if(blossom[base[x]]){
								base[x]=p;
								if(!seen[x]) seen[x]=true,q.push_back(x);
							}
					} else if(pre[v]<0){
						pre[v]=u;
						if(mate[v]<0){
							while(v>=0){
								int x=pre[v],next=mate[x];
								mate[x]=v;
								mate[v]=x;
								v=next;
							}
							found=true;
							break;
						}
						if(!seen[mate[v]]) seen[mate[v]]=true,q.push_back(mate[v]);
					}
				}
			}
		}
	return mate;
}

// 带权 Edmonds 带花树：求总权最大匹配，可留空点。内部用 1..n 及花编号。
// 重边只取较大者，自环和非正权边均可忽略。O(n^3) 时间，O(n^2) 空间。
template<bool Directed>
struct Graph<Directed>::WeightedBlossom{
	struct Link{
		int u=0,v=0;
		long long w=0;
	};

	int n,used,size;
	vector<vector<Link>> g;
	vector<vector<int>> flower,from;
	vector<FlowCost> label;
	// base 是当前最外层的花。state=-1/0/1 分别代表未访问、外点、内点。
	// slack[x] 是从外点连向 x 且对偶松弛量最小的边的起点。
	vector<int> mate,slack,base,parent,state,seen;
	int stamp=0;
	queue<int> q;

	explicit WeightedBlossom(int n)
	    :n(n),used(n),size(2*n+1),g(size,vector<Link>(size)),flower(size),from(size,vector<int>(n+1)),
	      label(size),mate(size),slack(size),base(size),parent(size),state(size),seen(size){
		for(int u=1;u<=n;++u) base[u]=from[u][u]=u;
	}

	void add(int u,int v,long long w){
		if(u!=v&&w>g[u][v].w) g[u][v]={u,v,w},g[v][u]={v,u,w};
	}

	FlowCost gap(Link e) const{return label[e.u]+label[e.v]-2*FlowCost(e.w);}

	void improve(int u,int x){
		if(!slack[x]||gap(g[u][x])<gap(g[slack[x]][x])) slack[x]=u;
	}

	void reset_slack(int x){
		slack[x]=0;
		for(int u=1;u<=n;++u)
			if(g[u][x].w&&base[u]!=x&&state[base[u]]==0) improve(u,x);
	}

	void enqueue(int x){
		if(x<=n)
			q.push(x);
		else
			for(int y:flower[x]) enqueue(y);
	}

	void set_base(int x,int b){
		base[x]=b;
		if(x>n)
			for(int y:flower[x]) set_base(y,b);
	}

	// 调整花的方向，使偶数段 0..p 构成交错路。
	int orient(int b,int x){
		auto &f=flower[b];
		int p=int(find(f.begin(),f.end(),x)-f.begin());
		if(p&1){
			std::reverse(f.begin()+1,f.end());
			p=(int)f.size()-p;
		}
		return p;
	}

	void link(int u,int v){
		Link e=g[u][v];
		mate[u]=e.v;
		if(u<=n) return;
		int x=from[u][e.u],p=orient(u,x);
		for(int i=0;i<p;++i) link(flower[u][i],flower[u][i^1]);
		link(x,v);
		rotate(flower[u].begin(),flower[u].begin()+p,flower[u].end());
	}

	void augment(int u,int v){
		while(u){
			int x=base[mate[u]];
			link(u,v);
			if(!x) break;
			v=x;
			u=base[parent[x]];
			link(x,u);
		}
	}

	int common(int u,int v){
		++stamp;
		while(u||v){
			if(u){
				if(seen[u]==stamp) return u;
				seen[u]=stamp;
				u=base[mate[u]];
				if(u) u=base[parent[u]];
			}
			swap(u,v);
		}
		return 0;
	}

	// 两个同树外点相连，沿交错路回溯到公共祖先 p。将所得奇环收缩为新外点。
	void contract(int u,int p,int v){
		int b=n+1;
		while(b<=used&&base[b]) ++b;
		used=max(used,b);
		label[b]=0;
		state[b]=0;
		mate[b]=mate[p];
		auto &f=flower[b];
		f={p};
		auto collect=[&](int x){
			while(x!=p){
				f.push_back(x);
				int y=base[mate[x]];
				f.push_back(y);
				enqueue(y);
				x=base[parent[y]];
			}
		};
		collect(u);
		std::reverse(f.begin()+1,f.end());
		collect(v);
		set_base(b,b);
		for(int x=1;x<=used;++x) g[b][x]=g[x][b]={};
		fill(from[b].begin(),from[b].end(),0);
		for(int y:f){
			for(int x=1;x<=used;++x)
				if(g[y][x].w&&(!g[b][x].w||gap(g[y][x])<gap(g[b][x]))){
					g[b][x]=g[y][x];
					g[x][b]=g[x][y];
				}
			for(int x=1;x<=n;++x)
				if(from[y][x]) from[b][x]=y;
		}
		reset_slack(b);
	}

	// 内花的对偶变量降至零，恢复入边到花基之间的交错路。
	void expand(int b){
		auto &f=flower[b];
		for(int x:f) set_base(x,x);
		int x=from[b][g[b][parent[b]].u],p=orient(b,x);
		for(int i=0;i<p;i+=2){
			int a=f[i],c=f[i+1];
			parent[a]=g[c][a].u;
			state[a]=1;
			state[c]=0;
			slack[a]=0;
			reset_slack(c);
			enqueue(c);
		}
		state[x]=1;
		parent[x]=parent[b];
		for(int i=p+1;i<(int)f.size();++i) state[f[i]]=-1,reset_slack(f[i]);
		base[b]=0;
	}

	bool tight(Link e){
		int u=base[e.u],v=base[e.v];
		if(state[v]==-1){
			parent[v]=e.u;
			state[v]=1;
			int x=base[mate[v]];
			slack[v]=slack[x]=0;
			state[x]=0;
			enqueue(x);
		} else if(state[v]==0){
			int p=common(u,v);
			if(!p){
				augment(u,v);
				augment(v,u);
				return true;
			}
			contract(u,p,v);
		}
		return false;
	}

	// 一个阶段只增广一次。没有新的紧边时，同步调整所有外点、内点与花的对偶变量。
	bool phase(){
		fill(state.begin(),state.end(),-1);
		fill(slack.begin(),slack.end(),0);
		q={};
		for(int x=1;x<=used;++x)
			if(base[x]==x&&!mate[x]) parent[x]=0,state[x]=0,enqueue(x);
		if(q.empty()) return false;
		for(;;){
			while(!q.empty()){
				int u=q.front();
				q.pop();
				if(state[base[u]]==1) continue;
				for(int v=1;v<=n;++v)
					if(g[u][v].w&&base[u]!=base[v]){
						if(!gap(g[u][v])){
							if(tight(g[u][v])) return true;
						} else
							improve(u,base[v]);
					}
			}
			FlowCost d=FlowCost(1)<<120;
			for(int b=n+1;b<=used;++b)
				if(base[b]==b&&state[b]==1) d=min(d,label[b]/2);
			for(int x=1;x<=used;++x)
				if(base[x]==x&&slack[x]){
					FlowCost z=gap(g[slack[x]][x]);
					if(state[x]==-1) d=min(d,z);
					if(state[x]==0) d=min(d,z/2);
				}
			for(int u=1;u<=n;++u){
				if(state[base[u]]==0){
					if(label[u]<=d) return false;
					label[u]-=d;
				} else if(state[base[u]]==1)
					label[u]+=d;
			}
			for(int b=n+1;b<=used;++b)
				if(base[b]==b){
					if(state[b]==0) label[b]+=2*d;
					if(state[b]==1) label[b]-=2*d;
				}
			for(int x=1;x<=used;++x)
				if(base[x]==x&&slack[x]&&base[slack[x]]!=x&&!gap(g[slack[x]][x])&&tight(g[slack[x]][x]))
					return true;
			for(int b=n+1;b<=used;++b)
				if(base[b]==b&&state[b]==1&&!label[b]) expand(b);
		}
	}

	pair<FlowCost,vector<int>> solve(){
		long long mx=0;
		for(int u=1;u<=n;++u)
			for(int v=1;v<=n;++v) mx=max(mx,g[u][v].w);
		fill(label.begin()+1,label.begin()+n+1,mx);
		while(phase()){}
		FlowCost total=0;
		vector<int> ans(n,-1);
		for(int u=1;u<=n;++u)
			if(mate[u]){
				ans[u-1]=mate[u]-1;
				if(mate[u]<u) total+=g[u][mate[u]].w;
			}
		return {total,move(ans)};
	}
};

template<bool Directed>
auto Graph<Directed>::general_weighted_matching() const -> pair<FlowCost,vector<int>>{
	static_assert(!Directed,"matching requires an undirected graph");
	WeightedBlossom b(n);
	for(auto e:edges) b.add(e.u+1,e.v+1,e.w);
	return b.solve();
}
