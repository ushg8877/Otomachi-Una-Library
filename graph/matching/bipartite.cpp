#ifndef OTOMACHI_GRAPH_MATCHING_BIPARTITE_CPP
#define OTOMACHI_GRAPH_MATCHING_BIPARTITE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/matching/bipartite.cpp
//
////////////////////////////////////////////////////////////////
struct Bipartite_Matching{
	struct edge{
		int u,v;
	};

	int base=1;
	int n=0,m=0;
	vector<edge> e;
	vector<int> matchL,matchR;

	void set(){
		base=1;
		n=m=0;
		e.clear();
		matchL.clear();
		matchR.clear();
	}

	void setN(int _n,int _m,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX-1&&0<=_m&&_m<INT_MAX);
		set();
		n=_n;
		base=first;
		m=_m;
		matchL.assign(n+base,base-1);
		matchR.assign(m+base,base-1);
	}

	void add_edge(int u,int v){
		assert(base<=u&&u<n+base&&base<=v&&v<m+base&&e.size()<INT_MAX);
		e.push_back({u,v});
	}

	// 从头求匹配，按左端点递增的顺序返回匹配点对。
	// 左右点号均从 base 开始，默认 1。matchL 和 matchR 中 base-1 表示未匹配。
	// 迭代 Hopcroft-Karp，时间 O((n+m+E)√(n+m))，空间 O(n+m+E)。
	vector<pair<int,int>> solve(){
		matchL.assign(n+base,base-1);
		matchR.assign(m+base,base-1);
		vector<int> head(n+2),to(e.size()),cur(n+1),level(n+1),q,path;
		for(auto [u,v]:e) head[u+1]++;
		partial_sum(head.begin(),head.end(),head.begin());
		copy_n(head.begin(),n+1,cur.begin());
		for(auto [u,v]:e) to[cur[u]++]=v;
		q.reserve(n);
		int cnt=0;
		for(int u=base;u<n+base;u++)
			for(int i=head[u];i<head[u+1];i++)
				if(matchR[to[i]]<base){
					matchL[u]=to[i];
					matchR[to[i]]=u;
					++cnt;
					break;
				}
		while(cnt<min(n,m)){
			fill(level.begin(),level.end(),-1);
			copy_n(head.begin(),n+1,cur.begin());
			q.clear();
			for(int u=base;u<n+base;++u)
				if(matchL[u]<base&&head[u]!=head[u+1]){
					level[u]=0;
					q.push_back(u);
				}
			int roots=q.size(),shortest=INT_MAX;
			for(int i=0;i<(int)q.size();++i){
				int u=q[i];
				if(level[u]>=shortest) break;
				for(int j=head[u];j<head[u+1];++j){
					int w=matchR[to[j]];
					if(w<base)
						shortest=level[u]+1;
					else if(level[w]<0){
						level[w]=level[u]+1;
						q.push_back(w);
					}
				}
			}
			if(shortest==INT_MAX) break;
			for(int i=0;i<roots;++i){
				int root=q[i];
				path.push_back(root);
				while(!path.empty()){
					int u=path.back();
					if(cur[u]==head[u+1]){
						level[u]=-1;
						path.pop_back();
						continue;
					}
					int v=to[cur[u]++],w=matchR[v];
					if(w>=base){
						if(level[w]==level[u]+1&&level[w]<shortest) path.push_back(w);
					} else if(level[u]+1==shortest){
						++cnt;
						while(!path.empty()){
							int x=path.back();
							path.pop_back();
							int old=matchL[x];
							matchL[x]=v;
							matchR[v]=x;
							level[x]=-1;
							v=old;
						}
					}
				}
			}
		}
		vector<pair<int,int>> ans;
		ans.reserve(cnt);
		for(int u=base;u<n+base;u++)
			if(matchL[u]>=base) ans.emplace_back(u,matchL[u]);
		return ans;
	}
};

// graph/matching/bipartite.cpp 结束
/////////////////////////

#endif
