#ifndef OTOMACHI_GRAPH_MATCHING_GENERAL_CPP
#define OTOMACHI_GRAPH_MATCHING_GENERAL_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/matching/general.cpp
//
////////////////////////////////////////////////////////////////
struct blossom{
	int base=1;
	int n=0;
	vector<vector<int>> edg;
	vector<int> match,pre,bel,q;
	vector<char> inq,vis,flower;

	// 点号从 first 开始，match[u]=first-1 表示未匹配。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX);
		n=_n;
		base=first;
		edg.assign(n+base,{});
		match.assign(n+base,base-1);
		pre.resize(n+1);
		bel.resize(n+1);
		q.resize(n+1);
		inq.resize(n+1);
		vis.resize(n+1);
		flower.resize(n+1);
	}

	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base);
		if(u==v) return;
		edg[u].push_back(v);
		edg[v].push_back(u);
	}

	int lca(int u,int v){
		fill(vis.begin(),vis.end(),false);
		while(1){
			u=bel[u];
			vis[u]=true;
			if(match[u]<base) break;
			u=pre[match[u]];
		}
		while(!vis[bel[v]]) v=pre[match[bel[v]]];
		return bel[v];
	}

	void shrink(int u,int v,int w){
		while(bel[u]!=w){
			flower[bel[u]]=flower[bel[match[u]]]=true;
			pre[u]=v;
			v=match[u];
			u=pre[v];
		}
	}

	bool BFS(int s){
		fill(inq.begin(),inq.end(),false);
		fill(pre.begin(),pre.end(),base-1);
		iota(bel.begin(),bel.end(),0);
		int h=0,t=0;
		q[t++]=s;
		inq[s]=true;
		while(h<t){
			int u=q[h++];
			for(int v:edg[u]){
				if(bel[u]==bel[v]||match[u]==v) continue;
				if(v==s||(match[v]>=base&&pre[match[v]]>=base)){
					int w=lca(u,v);
					fill(flower.begin(),flower.end(),false);
					shrink(u,v,w);
					shrink(v,u,w);
					for(int i=base;i<n+base;i++)
						if(flower[bel[i]]){
							bel[i]=w;
							if(!inq[i]) inq[i]=true,q[t++]=i;
						}
				} else if(pre[v]<base){
					pre[v]=u;
					if(match[v]<base){
						while(v>=base){
							int x=pre[v],y=match[x];
							match[v]=x;
							match[x]=v;
							v=y;
						}
						return true;
					}
					int x=match[v];
					inq[x]=true;
					q[t++]=x;
				}
			}
		}
		return false;
	}

	// 仅追加边后可调用 solve(true) 复用已有匹配；返回最终匹配边数。
	int solve(bool reuse=false){
		if(!reuse) fill(match.begin(),match.end(),base-1);
		int ans=0;
		for(int u=base;u<n+base;u++)
			if(match[u]<base){
				for(int v:edg[u])
					if(match[v]<base){
						match[u]=v;
						match[v]=u;
						++ans;
						break;
					}
			} else if(match[u]>u){
				++ans;
			}
		for(int i=base;i<n+base&&ans<n/2;i++)
			if(match[i]<base&&!edg[i].empty()) ans+=BFS(i);
		return ans;
	}
};

// graph/matching/general.cpp 结束
/////////////////////////

#endif
