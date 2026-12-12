#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 Tree 定义之后。
// 长链剖分可指定根。点分治与启发式合并使用 t.hld_init() 后的根。
struct Tree::LongChains{
	vector<int> child,top,height;
};

// O(n)。返回按子树高度选长儿子的链，height 计点；HLD 查询仍可使用。
inline Tree::LongChains Tree::long_chain_init(int rt){
	if(root!=rt) hld_init(rt);
	LongChains lc{vector<int>(n,-1),vector<int>(n),vector<int>(n,1)};
	for(auto it=rnk.rbegin();it!=rnk.rend();++it){
		int u=*it,p=parent[u];
		if(p!=-1&&lc.height[u]+1>lc.height[p]){
			lc.height[p]=lc.height[u]+1;
			lc.child[p]=u;
		}
	}
	for(int u:rnk){
		int p=parent[u];
		lc.top[u]=(p==-1||lc.child[p]!=u)?u:lc.top[p];
	}
	return lc;
}

// O(n log n)。返回点分树父亲，点分树根的父亲为 -1。
inline vector<int> Tree::centroid_decomposition() const{
	assert(root>=0);
	vector<int> centroid_parent(n,-1),local_parent(n),subtree_size(n),order;
	order.reserve(n);
	vector<char> removed(n);
	vector<pair<int,int>> todo{{root,-1}};
	while(!todo.empty()){
		auto [start,parent_center]=todo.back();
		todo.pop_back();
		order.clear();
		order.push_back(start);
		local_parent[start]=-1;
		for(size_t i=0;i<order.size();++i){
			int u=order[i];
			subtree_size[u]=1;
			for(auto [v,w]:adj[u])
				if(v!=local_parent[u]&&!removed[v]){
					local_parent[v]=u;
					order.push_back(v);
				}
		}
		int total=int(order.size()),center=start;
		// 第一个子树大小严格超过一半的点就是靠近 start 的重心。
		// 此前已处理的儿子都不超过一半，父亲所在的分支也小于一半。
		for(int i=total-1;i>=0;--i){
			int u=order[i];
			if(subtree_size[u]>total/2){
				center=u;
				break;
			}
			subtree_size[local_parent[u]]+=subtree_size[u];
		}
		centroid_parent[center]=parent_center;
		removed[center]=true;
		for(auto [v,w]:adj[center])
			if(!removed[v]) todo.push_back({v,center});
	}
	return centroid_parent;
}

// O(n log n) 次 update(u,+1/-1)，answer(u) 时恰好保留 u 子树。初态及结束均为空。
template<class Update,class Answer>
inline void Tree::dsu_on_tree(Update update,Answer answer) const{
	assert(root>=0);

	// 反向扫描重儿子优先的 DFS 序，轻子树先处理并清空，重子树留到父亲。
	// 轻子树在 DFS 序上恰好紧跟重子树，可以整段补回，无须再扫邻接表。
	for(auto it=rnk.rbegin();it!=rnk.rend();++it){
		int u=*it;
		update(u,1);
		if(heavy[u]!=-1)
			for(int i=low[heavy[u]]+1;i<=low[u];++i) update(rnk[i],1);
		answer(u);
		if(top[u]==u)
			for(int i=dfn[u];i<=low[u];++i) update(rnk[i],-1);
	}
}
