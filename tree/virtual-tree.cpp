// 已内嵌 tree/heavy-light-decomposition.cpp

#ifndef OTOMACHI_TREE_HEAVY_LIGHT_DECOMPOSITION_CPP
#define OTOMACHI_TREE_HEAVY_LIGHT_DECOMPOSITION_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/heavy-light-decomposition.cpp
//
////////////////////////////////////////////////////////////////
struct HLD{
	int n=0,m=0,rt=1,tot=0,base=1;
	vector<vector<int>> edg,st;
	vector<int> in,out,siz,ff,dep,dfn,hson,top,ed;

	// 点号与 DFS 序均从 base 开始。根深度为 1，空父亲和空儿子用 base-1 表示。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		base=first;
		assert(1<=_n&&_n<INT_MAX-1);
		n=_n;
		m=tot=0;
		rt=base;
		edg.assign(n+base,{});
		st.clear();
		in.assign(n+base,0);
		out.assign(n+base,0);
		siz.assign(n+base,0);
		ff.assign(n+base,0);
		dep.assign(n+base,0);
		dfn.assign(n+base,0);
		hson.assign(n+base,0);
		top.assign(n+base,0);
		ed.assign(n+base,0);
	}

	// 换根后原有预处理失效，须重新调用 build。
	void setRt(int u){
		assert(base<=u&&u<n+base);
		rt=u;
		tot=0;
	}

	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base&&u!=v);
		edg[u].push_back(v);
		edg[v].push_back(u);
		m++;
		tot=0;
	}

	int higher(int x,int y) const{return dep[x]<dep[y]?x:y;}

	// build() 沿用当前根，默认 O(n log n) 建 ST 表，O(1) 求 LCA。
	// build(-1,false) 保持当前根并跳过 ST 表，预处理时间与空间均为 O(n)，求 LCA 耗时 O(log n)。
	void build(int root=-1,bool fast_lca=true){
		if(root>=base) setRt(root);
		assert(base<=rt&&rt<n+base&&m==n-1);
		tot=0;
		fill(ff.begin(),ff.end(),-2);
		if(base) ff[0]=0;
		ff[rt]=base-1;
		dep[rt]=1;
		fill(siz.begin(),siz.end(),1);
		if(base) siz[0]=0;
		fill(hson.begin(),hson.end(),base-1);
		vector<int> q;
		q.reserve(n);
		q.push_back(rt);
		for(int i=0;i<(int)q.size();i++){
			int u=q[i];
			for(int v:edg[u])
				if(v!=ff[u]){
					assert(ff[v]==-2);
					ff[v]=u;
					dep[v]=dep[u]+1;
					q.push_back(v);
				}
		}
		assert((int)q.size()==n);
		for(int i=n-1;i>=0;i--){
			int u=q[i],p=ff[u];
			ed[u]=hson[u]>=base?ed[hson[u]]:u;
			if(p>=base){
				siz[p]+=siz[u];
				if(hson[p]<base||siz[u]>siz[hson[p]]) hson[p]=u;
			}
		}
		q.clear();
		q.push_back(rt);
		while(!q.empty()){
			int t=q.back();
			q.pop_back();
			for(int u=t;u>=base;u=hson[u]){
				top[u]=t;
				in[u]=base+tot++;
				dfn[in[u]]=u;
				out[u]=in[u]+siz[u]-1;
				if(hson[u]<base||siz[u]==1+siz[hson[u]]) continue;
				for(int i=(int)edg[u].size()-1;i>=0;i--){
					int v=edg[u][i];
					if(v!=ff[u]&&v!=hson[u]) q.push_back(v);
				}
			}
		}
		if(!fast_lca){
			st.clear();
			return;
		}
		st.resize(__lg(n)+1);
		st[0].resize(n+base);
		for(int i=base;i<n+base;i++) st[0][i]=ff[dfn[i]];
		// 查询的左端点总在根之后，首项只作建表占位。
		if(!base) st[0][0]=rt;
		for(int k=1;k<(int)st.size();k++){
			int len=n-(1<<k)+1;
			st[k].resize(len+base);
			for(int i=base;i<len+base;i++) st[k][i]=higher(st[k-1][i],st[k-1][i+(1<<(k-1))]);
		}
	}

	// 若 in[x] < in[y]，则 DFS 序区间 (in[x],in[y]] 内深度最小的父亲即为 LCA。
	int lca(int x,int y) const{
		assert(tot==n&&base<=min(x,y)&&max(x,y)<n+base);
		if(x==y) return x;
		if(st.empty()){
			while(top[x]!=top[y]){
				if(dep[top[x]]<dep[top[y]]) swap(x,y);
				x=ff[top[x]];
			}
			return higher(x,y);
		}
		x=in[x];
		y=in[y];
		if(x>y) swap(x,y);
		int k=__lg(y-x);
		return higher(st[k][x+1],st[k][y-(1<<k)+1]);
	}

	// 返回路径边数，复杂度与 lca() 相同。
	int dist(int u,int v) const{
		int p=lca(u,v);
		return (dep[u]-dep[p])+(dep[v]-dep[p]);
	}

	// 耗时 O(log n)，要求 0<=k<dep[u]，k=0 返回 u。
	int kth_anc(int u,int k) const{
		assert(tot==n&&base<=u&&u<n+base&&0<=k&&k<dep[u]);
		int target=dep[u]-k;
		while(dep[top[u]]>target) u=ff[top[u]];
		return dfn[in[u]-(dep[u]-target)];
	}

	// 耗时 O(log n)，f(l,r) 接收 DFS 序闭区间，不区分路径方向。
	// edge=true 时将边 (ff[u],u) 存在 in[u]，跳过 LCA。
	template<typename F>
	void for_path(int x,int y,F &&f,bool edge=false) const{
		assert(tot==n&&base<=min(x,y)&&max(x,y)<n+base);
		while(top[x]!=top[y]){
			if(dep[top[x]]<dep[top[y]]) swap(x,y);
			f(in[top[x]],in[x]);
			x=ff[top[x]];
		}
		if(dep[x]>dep[y]) swap(x,y);
		if(in[x]+edge<=in[y]) f(in[x]+edge,in[y]);
	}

	// 返回的区间与 for_path 相同。子树 u 对应 [in[u],out[u]]。
	vector<array<int,2>> index_of_path(int x,int y,bool edge=false) const{
		vector<array<int,2>> ans;
		ans.reserve(2*__lg(n)+1);
		for_path(x,y,[&](int l,int r){ans.push_back({l,r});},edge);
		return ans;
	}

	void output() const{
		cerr<<"root = "<<rt<<'\n';
		for(int u=base;u<n+base;u++)
			for(int v:edg[u])
				if(u<v) cerr<<u<<' '<<v<<'\n';
		cerr<<"dfn-order: ";
		for(int i=base;i<n+base;i++) cerr<<dfn[i]<<" \n"[i==n+base-1];
		cerr<<"top: ";
		for(int i=base;i<n+base;i++) cerr<<top[i]<<" \n"[i==n+base-1];
	}
};

// tree/heavy-light-decomposition.cpp 结束
/////////////////////////
// 换根或改边后须重新调用 build。
// 路径区间不区分方向，适用于满足交换律的合并。

#endif

#ifndef OTOMACHI_TREE_VIRTUAL_TREE_CPP
#define OTOMACHI_TREE_VIRTUAL_TREE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/virtual-tree.cpp
//
////////////////////////////////////////////////////////////////
struct VirtualTree{
	int n=0,rt=0,base=1;
	// 保留原点号。vs 按 DFS 序排列，ff[rt]=base-1，len[rt]=0。
	// key[u] 标记输入点，len[u] 是 ff[u] 到 u 的边数。
	vector<int> vs,ff,len,head,to,nxt;
	vector<char> key;

	// 点号从 base 开始，与原树一致。清空全部数据，时间和空间均为 O(n)。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		base=first;
		assert(1<=_n&&_n<INT_MAX-1);
		n=_n;
		rt=base-1;
		ff.assign(n+base,base-1);
		len.assign(n+base,0);
		head.assign(n+base,-1);
		key.assign(n+base,0);
		vs.clear();
		to.clear();
		nxt.clear();
	}

	// 仅清空当前虚树，保留缓冲区容量，耗时 O(vs.size())。
	void set(){
		for(int u:vs){
			ff[u]=base-1;
			len[u]=key[u]=0;
			head[u]=-1;
		}
		vs.clear();
		to.clear();
		nxt.clear();
		rt=base-1;
	}

	// 返回虚树根，空树返回 base-1。重复点自动合并。
	// root=true 时保留 tr.rt，只有它也在 a 中时才会标记为关键点。
	// 耗时为清空上棵虚树加 O(k log(k+1) + k 次 LCA 查询)。若 k>0，至多保留 2k−1 个点。
	// k 为输入项数，要求保留根时额外计入根。
	// 输入按 DFS 序排列时跳过排序。
	template<class Layout>
	int build(const Layout &tr,vector<int> a,bool root=false){
		assert(n>0&&tr.n==n&&tr.tot==n&&tr.in[tr.rt]==base);
		set();
		for(int u:a){
			assert(base<=u&&u<n+base);
			key[u]=1;
		}
		if(root) a.push_back(tr.rt);
		if(a.empty()) return base-1;
		auto cmp=[&](int u,int v){
			return tr.in[u]<tr.in[v];
		};
		if(!is_sorted(a.begin(),a.end(),cmp)) sort(a.begin(),a.end(),cmp);
		a.erase(unique(a.begin(),a.end()),a.end());
		// 先处理右侧子树，出栈顺序恰好与 DFS 序相反。
		vector<int> st;
		vs.reserve(min(size_t(n),2*a.size()-1));
		st.reserve(a.size());
		st.push_back(a.back());
		for(int i=(int)a.size()-2;i>=0;i--){
			int u=a[i],p=tr.lca(u,st.back());
			while(st.size()>1&&tr.dep[st[st.size()-2]]>=tr.dep[p]){
				int v=st.back();
				st.pop_back();
				ff[v]=st.back();
				vs.push_back(v);
			}
			if(st.back()!=p){
				ff[st.back()]=p;
				vs.push_back(st.back());
				st.back()=p;
			}
			if(u!=p) st.push_back(u);
		}
		while(st.size()>1){
			int v=st.back();
			st.pop_back();
			ff[v]=st.back();
			vs.push_back(v);
		}
		rt=st.back();
		vs.push_back(rt);
		reverse(vs.begin(),vs.end());
		to.reserve(vs.size()-1);
		nxt.reserve(vs.size()-1);
		for(int i=1;i<(int)vs.size();i++){
			int u=vs[i],p=ff[u];
			len[u]=tr.dep[u]-tr.dep[p];
			to.push_back(u);
			nxt.push_back(head[p]);
			head[p]=to.size()-1;
		}
		return rt;
	}

	// 孩子使用原点号，虚树边 (u,v) 的长度为 len[v]。
	template<typename F>
	void for_child(int u,F &&f) const{
		assert(base<=u&&u<n+base);
		for(int i=head[u];i!=-1;i=nxt[i]) f(to[i]);
	}

	// 先处理子节点，再处理父节点，适合虚树 DP。
	template<typename F>
	void for_dp(F &&f) const{
		for(int i=(int)vs.size()-1;i>=0;i--) f(vs[i]);
	}
};

// tree/virtual-tree.cpp 结束
/////////////////////////
// 调用 vt.build() 前须先 tr.build()，修改原树后两者均须重建。

#endif
