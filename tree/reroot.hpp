#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 Tree 定义之后。
// 换根 DP，邻居贡献严格按 adj[u] 顺序相加，Info{} 为单位元。
// finish(sum,u) 加入点 u；lift(value,from,to,w) 把一侧的结果沿边传给另一侧。
// 两次迭代遍历，O(n) 次合并、O(n) 空间；返回以每个点为根的答案。
// 例：各点到最远点的距离（允许选自己）。
// struct Far { long long d=0; Far operator+(Far b)const{return {max(d,b.d)};} };
// auto ans=t.rerooting<Far>([](Far x,int){return x;},
//     [](Far x,int,int,long long w){return Far{x.d+w};});
template<class Info,class Finish,class Lift>
inline vector<Info> Tree::rerooting(Finish finish,Lift lift) const{
	assert(root>=0);
	// down[u] 是 u 传给父亲的贡献。正向处理 u 前，ans[u] 暂存父亲传来的贡献。
	vector<Info> down(n),ans(n),prefix;
	for(auto it=rnk.rbegin();it!=rnk.rend();++it){
		int u=*it;
		Info sum{};
		Weight w=0;
		for(auto e:adj[u]){
			if(e.to==parent[u])
				w=e.w;
			else
				sum=sum+down[e.to];
		}
		if(u!=root) down[u]=lift(finish(sum,u),u,parent[u],w);
	}
	for(int u:rnk){
		const auto &edges=adj[u];
		int k=int(edges.size());
		if(u!=root&&k==1){
			ans[u]=finish(ans[u],u);
			continue;
		}
		if(int(prefix.size())<=k) prefix.resize(k+1);
		auto contribution=[&](int v) -> const Info&{
			return v==parent[u]?ans[u]:down[v];
		};
		for(int i=0;i<k;++i) prefix[i+1]=prefix[i]+contribution(edges[i].to);
		Info suffix{};
		for(int i=k-1;i>=0;--i){
			auto [v,w]=edges[i];
			if(v!=parent[u]) ans[v]=lift(finish(prefix[i]+suffix,u),u,v,w);
			if(i) suffix=contribution(v)+suffix;
		}
		ans[u]=finish(prefix[k],u);
	}
	return ans;
}
