#pragma once
#include "../basic.hpp"

// 最大流与最小割。g.add_edge(u,v,c) 的 c 为容量，容量之和须在 long long 范围内。
// 仅求割时不需要费用。每条边压成一对互为反向的弧，按起点连续存放。
// 无向边的反向余量可能达到两倍原容量，用无符号数存储。
template<bool Directed>
struct Graph<Directed>::CutNetwork{
	struct Arc{
		int to;
		unsigned rev;
		unsigned long long left;
	};

	vector<unsigned> head,cur;
	vector<Arc> arc;
	vector<int> level,queue,path;

	explicit CutNetwork(const Graph &g):head(g.n+1),cur(g.n),arc(g.edges.size()*2),level(g.n){
		for(int u=0;u<g.n;++u){
			cur[u]=head[u];
			head[u+1]=head[u]+g.adj[u].size();
			if constexpr(Directed) head[u+1]+=g.indegree[u];
		}
		for(auto [u,v,w]:g.edges){
			assert(w>=0);
			unsigned i=cur[u]++,j=cur[v]++;
			arc[i]={v,j,static_cast<unsigned long long>(w)};
			arc[j]={u,i,Directed?0ULL:static_cast<unsigned long long>(w)};
		}
		queue.reserve(g.n);
	}

	bool bfs(int s,int t){
		fill(level.begin(),level.end(),-1);
		level[s]=0;
		queue.assign(1,s);
		for(size_t i=0;i<queue.size();++i){
			int u=queue[i];
			for(unsigned j=head[u];j<head[u+1];++j){
				const auto &e=arc[j];
				if(!e.left||level[e.to]>=0) continue;
				level[e.to]=level[u]+1;
				if(e.to==t) return true;
				queue.push_back(e.to);
			}
		}
		return false;
	}

	long long solve(int s,int t){
		unsigned long long total=0;
		while(bfs(s,t)){
			copy_n(head.begin(),cur.size(),cur.begin());
			int u=s;
			path.clear();
			for(;;){
				if(u==t){
					unsigned long long f=ULLONG_MAX;
					for(int v:path) f=min(f,arc[cur[v]].left);
					size_t cut=path.size();
					for(size_t i=0;i<path.size();++i){
						Arc &e=arc[cur[path[i]]];
						e.left-=f;
						arc[e.rev].left+=f;
						if(!e.left) cut=min(cut,i);
					}
					total+=f;
					assert(total<=LLONG_MAX);
					u=path[cut];
					++cur[u];
					path.resize(cut);
					continue;
				}
				unsigned &i=cur[u];
				while(i<head[u+1]&&(!arc[i].left||level[arc[i].to]!=level[u]+1)) ++i;
				if(i==head[u+1]){
					level[u]=-1;
					if(u==s) break;
					u=path.back();
					path.pop_back();
					++cur[u];
				} else{
					path.push_back(u);
					u=arc[i].to;
				}
			}
		}
		return (long long)total;
	}
};

template<bool Directed>
auto Graph<Directed>::max_flow(int s,int t) const -> long long{
	check_flow_st(s,t);
	return CutNetwork(*this).solve(s,t);
}

// 返回割值和源侧标记。最后一次 BFS 已得到残量网络中从源点可达的所有点。
template<bool Directed>
auto Graph<Directed>::min_cut(int s,int t) const -> pair<long long,vector<char>>{
	check_flow_st(s,t);
	CutNetwork net(*this);
	long long f=net.solve(s,t);
	vector<char> side(n);
	for(int u:net.queue) side[u]=true;
	return {f,move(side)};
}
