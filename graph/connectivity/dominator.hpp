#pragma once
#include "../basic.hpp"

// 有向图的支配树。
// 支配树 Lengauer-Tarjan，O((n+m) log n)。返回直接支配点，根为自身，不可达为 -1。
template<bool Directed>
auto Graph<Directed>::build_dominator_tree(int s) const -> vector<int>{
	static_assert(Directed,"dominators require a directed graph");
	assert(0<=s&&s<n);
	auto d=dfs_forest(s);
	int k=(int)d.order.size();
	// 前驱用连续区间存储。只计算可达点，按原来的 DFS 顺序写入区间。
	vector<int> offset(k+1);
	for(int u:d.order)
		for(auto a:adj[u]) ++offset[d.tin[a.to]+1];
	partial_sum(offset.begin(),offset.end(),offset.begin());
	vector<int> pred(offset.back());
	vector<int> next(k),bucket(k,-1);
	copy_n(offset.begin(),k,next.begin());
	for(int u:d.order)
		for(auto a:adj[u]) pred[next[d.tin[a.to]]++]=d.tin[u];
	vector<int> semi(k),best(k),ancestor(k,-1),idom(k),path;
	iota(semi.begin(),semi.end(),0);
	best=semi;
	// 数组下标均为 DFS 序。eval(v) 压缩祖先路径，并返回路径上 semi 最小的点。
	auto eval=[&](int v){
		path.clear();
		for(int x=v;ancestor[x]>=0&&ancestor[ancestor[x]]>=0;x=ancestor[x]) path.push_back(x);
		for(auto it=path.rbegin();it!=path.rend();++it){
			int x=*it,p=ancestor[x];
			if(semi[best[p]]<semi[best[x]]) best[x]=best[p];
			ancestor[x]=ancestor[p];
		}
		return best[v];
	};
	// 逆序确定半支配点，等父边连入并查集后再求 bucket 中的候选直接支配点。
	for(int w=k-1;w>0;--w){
		for(int j=offset[w];j<offset[w+1];++j) semi[w]=min(semi[w],semi[eval(pred[j])]);
		next[w]=bucket[semi[w]];
		bucket[semi[w]]=w;
		int p=d.tin[d.parent[d.order[w]]];
		ancestor[w]=p;
		for(int v=bucket[p];v>=0;v=next[v]){
			int u=eval(v);
			idom[v]=semi[u]<semi[v]?u:p;
		}
		bucket[p]=-1;
	}
	vector<int> answer(n,-1);
	answer[s]=s;
	for(int i=1;i<k;++i){
		if(idom[i]!=semi[i]) idom[i]=idom[idom[i]];
		answer[d.order[i]]=d.order[idom[i]];
	}
	return answer;
}
