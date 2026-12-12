#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 Tree 定义之后。
// 先调用 t.hld_init()。例如 auto vt=t.build_virtual_tree({0,2,5});
struct Tree::VirtualTree{
	// vertex 保留原点号，parent 存 vertex 内下标，根为 -1。weight 为向父亲的距离。
	vector<int> vertex,parent;
	vector<Weight> weight;
};

// O(k log k + k log n)；自动补 LCA，合并重复点。
inline Tree::VirtualTree Tree::build_virtual_tree(vector<int> a) const{
	assert(root>=0);
	auto by_dfn=[&](int u,int v){
		return dfn[u]<dfn[v];
	};
	if(a.empty()) return {};
	if(!is_sorted(a.begin(),a.end(),by_dfn)) sort(a.begin(),a.end(),by_dfn);
	a.erase(unique(a.begin(),a.end()),a.end());
	// 从右往左扫描，弹栈时依次得到反 DFS 序的所有点，包括补入的 LCA。
	VirtualTree vt;
	vt.vertex.reserve(min(size_t(n),2*a.size()-1));
	vector<int> st;
	st.reserve(a.size());
	st.push_back(a.back());
	for(int i=int(a.size())-2;i>=0;--i){
		int u=a[i],p=lca(u,st.back());
		while(st.size()>1&&depth[st[st.size()-2]]>=depth[p]){
			vt.vertex.push_back(st.back());
			st.pop_back();
		}
		if(st.back()!=p){
			vt.vertex.push_back(st.back());
			st.back()=p;
		}
		if(u!=p) st.push_back(u);
	}
	vt.vertex.insert(vt.vertex.end(),st.rbegin(),st.rend());
	reverse(vt.vertex.begin(),vt.vertex.end());
	st.clear();
	vt.parent.reserve(vt.vertex.size());
	vt.weight.reserve(vt.vertex.size());
	for(int i=0;i<int(vt.vertex.size());++i){
		int u=vt.vertex[i];
		while(!st.empty()&&low[vt.vertex[st.back()]]<dfn[u]) st.pop_back();
		vt.parent.push_back(st.empty()?-1:st.back());
		vt.weight.push_back(st.empty()?0:root_dist[u]-root_dist[vt.vertex[st.back()]]);
		st.push_back(i);
	}
	return vt;
}
