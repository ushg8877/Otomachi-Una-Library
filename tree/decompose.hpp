// 已内嵌 tree/basic.hpp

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

#ifndef OTOMACHI_TREE_DECOMPOSE_HPP
#define OTOMACHI_TREE_DECOMPOSE_HPP

// 长链剖分可指定根。点分治与启发式合并使用 t.hld_init() 后的根。
struct Tree::LongChains{
	vector<int> child,top,height;
};

// O(n)。返回按子树高度选长儿子的链，height 计点；HLD 查询仍可使用。
inline Tree::LongChains Tree::long_chain_init(int rt){
	if(rt==-1) rt=base;
	if(root!=rt) hld_init(rt);
	LongChains lc{vector<int>(n+base,-1),vector<int>(n+base),vector<int>(n+base,1)};
	for(int idx=n+base-1;idx>=base;--idx){
		int u=rnk[idx],p=parent[u];
		if(p!=-1&&lc.height[u]+1>lc.height[p]){
			lc.height[p]=lc.height[u]+1;
			lc.child[p]=u;
		}
	}
	for(int i=base;i<n+base;++i){
		int u=rnk[i];
		int p=parent[u];
		lc.top[u]=(p==-1||lc.child[p]!=u)?u:lc.top[p];
	}
	return lc;
}

// O(n log n)。返回点分树父亲，点分树根的父亲为 -1。
inline vector<int> Tree::centroid_decomposition() const{
	assert(root>=0);
	vector<int> centroid_parent(n+base,-1),local_parent(n+base),subtree_size(n+base),order;
	order.reserve(n);
	vector<char> removed(n+base);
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
	for(int idx=n+base-1;idx>=base;--idx){
		int u=rnk[idx];
		update(u,1);
		if(heavy[u]!=-1)
			for(int i=low[heavy[u]]+1;i<=low[u];++i) update(rnk[i],1);
		answer(u);
		if(top[u]==u)
			for(int i=dfn[u];i<=low[u];++i) update(rnk[i],-1);
	}
}

#endif
