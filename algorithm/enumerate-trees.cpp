// 已内嵌 tree/code.hpp

#ifndef OTOMACHI_TREE_BASIC_HPP
#define OTOMACHI_TREE_BASIC_HPP

// Tree t(n); t.read_fa(); t.hld_init(); int p=t.lca(u,v);
// Tree(n,base=1) 的点号和 DFS 序均为 [base,base+n)。按点或 DFS 序索引的数组长 n+base。
// read_* 默认输入点号从 base 开始。Tree t(n,0); t.read_edge(n-1,1); 可把输入的 1..n 转为 0..n-1。
// 欧拉游走、路径、重心等顺序列表不补空位，元素均为实际点号。
// 加完 n-1 条无向边后调用 hld_init / lca_init / euler_tour 任意一个，均为 O(n)。
// 根深度为 0，parent[root]=-1。子树占 dfn 闭区间 [dfn[u],low[u]]，rnk 是 dfn 的逆。
// 距离和直径按边权和计算。所有路径权和须在 long long 范围内。
// 只用于非空连通无环树。换根或改边后重新调用 hld_init(root)。
struct Tree{
	using Weight=long long;

	struct Edge{
		int to;
		Weight w;
	};

	int n,base,m=0,root=-1;
	vector<vector<Edge>> adj;
	vector<int> parent,depth,sz,heavy,top,dfn,low,rnk,euler;
	vector<Weight> root_dist;

	explicit Tree(int count=0,int first=1):n(count),base(first){
		assert(0<=n&&n<INT_MAX&&(base==0||base==1));
		adj.resize(n+base);
	}

	void resize(int count,int first){ *this=Tree(count,first);}

	void resize(int count){resize(count,base);}

	void clear(){resize(0);}

	void add_edge(int u,int v,Weight w=1){
		assert(base<=u&&u<n+base&&base<=v&&v<n+base&&u!=v);
		adj[u].push_back({v,w});
		adj[v].push_back({u,w});
		++m;
		root=-1;
	}

	void read_edge(int count,int off=-1,istream &in=cin){
		if(off==-1) off=base;
		for(int i=0,u,v;i<count;++i){
			in>>u>>v;
			add_edge(u-off+base,v-off+base);
		}
	}

	void read_wedge(int count,int off=-1,istream &in=cin){
		if(off==-1) off=base;
		for(int i=0,u,v;i<count;++i){
			Weight w;
			in>>u>>v>>w;
			add_edge(u-off+base,v-off+base,w);
		}
	}

	void read_fa(int off=-1,istream &in=cin){
		if(off==-1) off=base;
		for(int u=base+1,p;u<n+base;++u){
			in>>p;
			add_edge(p-off+base,u);
		}
	}

	void read_wfa(int off=-1,istream &in=cin){
		if(off==-1) off=base;
		for(int u=base+1,p;u<n+base;++u){
			Weight w;
			in>>p>>w;
			add_edge(p-off+base,u,w);
		}
	}

	// 先按父先子后的顺序访问，逆序求子树大小，再逐条铺开重链。
	// 每条重链和每棵子树都占连续区间，heads 保存待访问的重链链头。
	void hld_init(int rt=-1){
		if(rt==-1) rt=base;
		assert(base<=rt&&rt<n+base&&m==n-1);
		int limit=n+base;
		root=rt;
		parent.assign(limit,-2);
		parent[rt]=-1;
		if(base) parent[0]=-1;
		depth.assign(limit,0);
		root_dist.assign(limit,0);
		vector<int> order;
		order.reserve(n);
		order.push_back(rt);
		for(size_t i=0;i<order.size();++i){
			int u=order[i];
			for(auto [v,w]:adj[u])
				if(v!=parent[u]){
					assert(parent[v]==-2);
					parent[v]=u;
					depth[v]=depth[u]+1;
					root_dist[v]=root_dist[u]+w;
					order.push_back(v);
				}
		}
		assert(int(order.size())==n);
		sz.assign(limit,1);
		if(base) sz[0]=0;
		heavy.assign(limit,-1);
		for(int i=n-1;i>0;--i){
			int u=order[i],p=parent[u];
			sz[p]+=sz[u];
			if(heavy[p]<0||sz[u]>sz[heavy[p]]) heavy[p]=u;
		}
		top.resize(limit);
		dfn.resize(limit);
		low.resize(limit);
		rnk.assign(base,-1);
		rnk.reserve(limit);
		auto &heads=order;
		heads.clear();
		heads.push_back(rt);
		while(!heads.empty()){
			int h=heads.back();
			heads.pop_back();
			for(int u=h;u!=-1;u=heavy[u]){
				top[u]=h;
				dfn[u]=int(rnk.size());
				low[u]=dfn[u]+sz[u]-1;
				rnk.push_back(u);
				if(heavy[u]<0||sz[u]==sz[heavy[u]]+1) continue;
				for(auto [v,w]:adj[u])
					if(parent[v]==u&&v!=heavy[u]) heads.push_back(v);
			}
		}
		// 按重儿子优先的 DFS 序补回溯步，euler 共 2n-1 项。
		euler.clear();
		euler.reserve(2ULL*n-1);
		euler.push_back(rt);
		int last=rt;
		for(int i=base+1;i<limit;++i){
			int v=rnk[i];
			while(last!=parent[v]){
				last=parent[last];
				euler.push_back(last);
			}
			euler.push_back(v);
			last=v;
		}
		while(last!=rt){
			last=parent[last];
			euler.push_back(last);
		}
	}

	void lca_init(int rt=-1){hld_init(rt);}

	void euler_tour(int rt=-1){hld_init(rt);}

	bool is_ancestor(int u,int v) const{
		assert(root>=0);
		return dfn[u]<=dfn[v]&&dfn[v]<=low[u];
	}

	int lca(int u,int v) const{
		assert(root>=0);
		// DFS 序靠后的链头必非另一点的祖先，直接跳过整条链。
		while(top[u]!=top[v]){
			if(dfn[top[u]]<dfn[top[v]]) swap(u,v);
			u=parent[top[u]];
		}
		return dfn[u]<dfn[v]?u:v;
	}

	Weight dist(int u,int v) const{
		int p=lca(u,v);
		return Weight((__int128)root_dist[u]+root_dist[v]-2*(__int128)root_dist[p]);
	}

	// k 计边，k=0 返回 u，越界返回 -1。
	int kth_ancestor(int u,int k) const{
		assert(root>=0);
		if(k<0||k>depth[u]) return -1;
		int target=depth[u]-k;
		while(target<depth[top[u]]) u=parent[top[u]];
		return rnk[dfn[u]-(depth[u]-target)];
	}

	int jump(int u,int v,int k) const{
		int p=lca(u,v),first=depth[u]-depth[p],len=first+(depth[v]-depth[p]);
		if(k<0||k>len) return -1;
		return k<=first?kth_ancestor(u,k):kth_ancestor(v,len-k);
	}

	// 临时把 rt 当根，无需重建重链剖分。单次 O(log n)。
	int rooted_lca(int u,int v,int rt) const{
		int a=lca(u,v),b=lca(u,rt),c=lca(v,rt);
		return a==b?c:a==c?b:a;
	}

	int rooted_size(int u,int rt) const{
		if(u==rt) return n;
		if(!is_ancestor(u,rt)) return sz[u];
		return n-sz[kth_ancestor(rt,depth[rt]-depth[u]-1)];
	}

	// 按 u 到 v 的行走顺序返回 dfn 闭区间，端点递减表示倒序。
	// edge=true 时以较深端点代表边，略过 LCA。
	vector<pair<int,int>> get_path_segments(int u,int v,bool edge=false) const{
		assert(root>=0);
		// 每跨一条轻边，所在子树规模至少翻倍。两端各至多 31 段。
		array<int,2> part[64];
		int l=0,r=64;
		while(top[u]!=top[v]){
			if(depth[top[u]]>=depth[top[v]]){
				part[l++]={dfn[u],dfn[top[u]]};
				u=parent[top[u]];
			} else{
				part[--r]={dfn[top[v]],dfn[v]};
				v=parent[top[v]];
			}
		}
		if(u!=v||!edge){
			if(depth[u]>=depth[v])
				part[l++]={dfn[u],dfn[v]+edge};
			else
				part[l++]={dfn[u]+edge,dfn[v]};
		}
		vector<pair<int,int>> result;
		result.reserve(l+64-r);
		for(int i=0;i<l;++i) result.emplace_back(part[i][0],part[i][1]);
		for(int i=r;i<64;++i) result.emplace_back(part[i][0],part[i][1]);
		return result;
	}

	// 重心按点数判断，O(n)，返回全部重心。
	vector<int> tree_centroids() const{
		assert(root>=0);
		vector<int> res;
		for(int u=base;u<n+base;++u){
			int biggest=n-sz[u];
			if(heavy[u]!=-1) biggest=max(biggest,sz[heavy[u]]);
			if(biggest<=n/2) res.push_back(u);
		}
		return res;
	}

	struct Diameter{
		Weight length;
		int u,v;
		vector<int> path;
	};

	// O(n)，允许负权。n>1 时两端点不同；n=1 时返回长度 0。
	Diameter tree_diameter() const{
		assert(root>=0);
		if(n==1) return {0,root,root,{root}};
		vector<Weight> down(n+base,0);
		vector<int> end(n+base);
		iota(end.begin(),end.end(),0);
		Diameter best{0,-1,-1,{}};
		for(int i=n+base-1;i>=base;--i){
			int u=rnk[i];
			for(auto [v,w]:adj[u])
				if(parent[v]==u){
					Weight branch=w+down[v],len=branch+down[u];
					if(best.u<0||len>best.length) best={len,end[u],end[v],{}};
					if(branch>down[u]){
						down[u]=branch;
						end[u]=end[v];
					}
				}
		}
		for(auto [a,b]:get_path_segments(best.u,best.v)){
			for(int i=a;;i+=(a<b?1:-1)){
				best.path.push_back(rnk[i]);
				if(i==b) break;
			}
		}
		return best;
	}

	// 扩展 tree/virtual.hpp
	struct VirtualTree;
	VirtualTree build_virtual_tree(vector<int> a) const;

	// 扩展 tree/reroot.hpp
	template<class Info,class Finish,class Lift>
	vector<Info> rerooting(Finish finish,Lift lift) const;

	// 扩展 tree/decompose.hpp
	struct LongChains;
	LongChains long_chain_init(int rt=-1);
	vector<int> centroid_decomposition() const;
	template<class Update,class Answer>
	void dsu_on_tree(Update update,Answer answer) const;

	// 扩展 tree/code.hpp
	using Hash=unsigned long long;
	static Hash mix(Hash x);
	Hash tree_hash(int rt) const;
	Hash tree_hash() const;
	vector<int> to_prufer() const;
	static Tree from_prufer(const vector<int> &code,int count=-1,int base=1);

private:
	Hash hash_at(const vector<int> &roots) const;
	// 扩展结束
};

#endif

#ifndef OTOMACHI_TREE_CODE_HPP
#define OTOMACHI_TREE_CODE_HPP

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
	assert(root>=0&&base<=rt&&rt<n+base);
	return hash_at({rt});
}

inline Tree::Hash Tree::tree_hash() const{return hash_at(tree_centroids());}

inline Tree::Hash Tree::hash_at(const vector<int> &roots) const{
	// 先按现有重链剖分的根计算子树哈希，只翻转通往候选根的路径。
	vector<Hash> down(n+base,1);
	for(int i=n+base-1;i>base;--i){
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

// Prüfer 编解码均为 O(n)。始终移除最小叶子，最后剩余的两点中一定有最大编号点。
// 指针只前进；唯有刚降为叶子的点可能小于已经扫过的所有候选。
inline vector<int> Tree::to_prufer() const{
	assert(root>=0);
	if(n<=2) return {};
	vector<int> degree(n+base),code;
	code.reserve(n-2);
	for(int u=base;u<n+base;++u) degree[u]=int(adj[u].size());
	int ptr=base;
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

// 编码不补空位，其中的点号从 base 开始。空序列默认还原两点树，单点树请传 count=1。
inline Tree Tree::from_prufer(const vector<int> &code,int count,int base){
	if(count==-1) count=int(code.size())+2;
	assert(count>=1&&int(code.size())==max(0,count-2));
	Tree t(count,base);
	if(count==1) return t;
	vector<int> degree(count+base,1);
	for(int u:code){
		assert(base<=u&&u<count+base);
		++degree[u];
	}
	for(int u=base;u<count+base;++u) t.adj[u].reserve(degree[u]);
	int ptr=base;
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
	t.add_edge(leaf,count+base-1);
	return t;
}

#endif

#ifndef OTOMACHI_ALGORITHM_ENUMERATE_TREES_CPP
#define OTOMACHI_ALGORITHM_ENUMERATE_TREES_CPP

// 枚举点号 [base,base+n) 的所有标号树。每棵树恰好一次，n>=2 时共 n^(n-2) 棵。
// 流式用法 enum_trees(n,[&](Tree& t){ t.hld_init(); ... }); 回调结束后 t 失效。
template<class Visit,enable_if_t<is_invocable_v<Visit &,Tree &>,int> = 0>
void enum_trees(int n,Visit &&visit,int base=1){
	assert(n>=1&&n<INT_MAX&&(base==0||base==1));
	vector<int> code(max(0,n-2),base);
	for(;;){
		auto tree=Tree::from_prufer(code,n,base);
		visit(tree);
		int pos=0;
		while(pos<(int)code.size()&&++code[pos]==n+base) code[pos++]=base;
		if(pos==(int)code.size()) break;
	}
}

template<class Visit>
void enum_trees(int n,int base,Visit &&visit){
	enum_trees(n,forward<Visit>(visit),base);
}

inline vector<Tree> enum_trees(int n,int base=1){
	vector<Tree> out;
	enum_trees(n,[&](Tree &t){out.push_back(move(t));},base);
	return out;
}

#endif
