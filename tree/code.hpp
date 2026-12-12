#pragma once
#include "basic.hpp"

// 手动粘贴从这里开始，接在 Tree 定义之后。
// Tree t=Tree::from_prufer({1,1}); t.hld_init(); auto code=t.to_prufer();
// O(n) 的无标号树形哈希，忽略边权。哈希相同有碰撞可能。
// tree_hash(rt) 视 rt 为根；tree_hash() 比较无根树（取重心作为候选根）。

inline Tree::Hash Tree::mix(Hash x){
	x+=0x9e3779b97f4a7c15ULL;
	x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
	x=(x^(x>>27))*0x94d049bb133111ebULL;
	return x^(x>>31);
}

inline Tree::Hash Tree::tree_hash(int rt) const{
	assert(root>=0&&0<=rt&&rt<n);
	return hash_at({rt});
}

inline Tree::Hash Tree::tree_hash() const{return hash_at(tree_centroids());}

inline Tree::Hash Tree::hash_at(const vector<int> &roots) const{
	// 先按现有重链剖分的根计算子树哈希，只翻转通往候选根的路径。
	vector<Hash> down(n,1);
	for(int i=n-1;i>0;--i){
		int u=rnk[i];
		down[parent[u]]+=mix(down[u]);
	}
	Hash best=~Hash(0);
	vector<int> path;
	for(int rt:roots){
		path.clear();
		for(int u=rt;u!=root;u=parent[u]) path.push_back(u);
		Hash sum=down[root];
		for(auto it=path.rbegin();it!=path.rend();++it){
			Hash child=down[*it];
			sum=child+mix(sum-mix(child));
		}
		best=min(best,mix(sum));
	}
	return best;
}

// Prüfer 编解码均为 O(n)。始终移除最小叶子，最后剩余的两点中一定有 n-1。
// 指针只前进；唯有刚降为叶子的点可能小于已经扫过的所有候选。
inline vector<int> Tree::to_prufer() const{
	assert(root>=0);
	if(n<=2) return {};
	vector<int> degree(n),code;
	code.reserve(n-2);
	for(int u=0;u<n;++u) degree[u]=int(adj[u].size());
	int ptr=0;
	while(degree[ptr]!=1) ++ptr;
	int leaf=ptr;
	for(int i=0;i<n-2;++i){
		degree[leaf]=0;
		for(auto e:adj[leaf])
			if(degree[e.to]){
				int u=e.to;
				code.push_back(u);
				if(--degree[u]==1&&u<ptr)
					leaf=u;
				else{
					do{
						++ptr;
					} while(degree[ptr]!=1);
					leaf=ptr;
				}
				break;
			}
	}
	return code;
}

// 空序列默认还原两点树。还原单点树请显式传 count=1。
inline Tree Tree::from_prufer(const vector<int> &code,int count){
	if(count==-1) count=int(code.size())+2;
	assert(count>=1&&int(code.size())==max(0,count-2));
	Tree t(count);
	if(count==1) return t;
	vector<int> degree(count,1);
	for(int u:code){
		assert(0<=u&&u<count);
		++degree[u];
	}
	for(int u=0;u<count;++u) t.adj[u].reserve(degree[u]);
	int ptr=0;
	while(degree[ptr]!=1) ++ptr;
	int leaf=ptr;
	for(int u:code){
		t.add_edge(leaf,u);
		if(--degree[u]==1&&u<ptr)
			leaf=u;
		else{
			do{
				++ptr;
			} while(degree[ptr]!=1);
			leaf=ptr;
		}
	}
	t.add_edge(leaf,count-1);
	return t;
}
