////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/virtual-tree.cpp
//
////////////////////////////////////////////////////////////////
struct VirtualTree{
	int n=0,rt=0;
	// 保留原点号。vs 按 DFS 序排列，ff[rt]=len[rt]=0。
	// key[u] 标记输入点，len[u] 是 ff[u] 到 u 的边数。
	vector<int> vs,ff,len,head,to,nxt;
	vector<char> key;

	// 点号 1..n。清空全部数据，时间和空间均为 O(n)。
	void setN(int _n){
		assert(1<=_n&&_n<INT_MAX-1);
		n=_n;
		rt=0;
		ff.assign(n+1,0);
		len.assign(n+1,0);
		head.assign(n+1,-1);
		key.assign(n+1,0);
		vs.clear();
		to.clear();
		nxt.clear();
	}

	// 仅清空当前虚树，保留缓冲区容量，耗时 O(vs.size())。
	void set(){
		for(int u:vs){
			ff[u]=len[u]=key[u]=0;
			head[u]=-1;
		}
		vs.clear();
		to.clear();
		nxt.clear();
		rt=0;
	}

	// 返回虚树根，空树返回 0。重复点自动合并。
	// root=true 时保留 tr.rt，只有它也在 a 中时才会标记为关键点。
	// 耗时为清空上棵虚树加 O(k log(k+1) + k 次 LCA 查询)。若 k>0，至多保留 2k−1 个点。
	// k 为输入项数，要求保留根时额外计入根。
	// 输入按 DFS 序排列时跳过排序。
	template<class Layout>
	int build(const Layout &tr,vector<int> a,bool root=false){
		assert(n>0&&tr.n==n&&tr.tot==n);
		set();
		for(int u:a){
			assert(1<=u&&u<=n);
			key[u]=1;
		}
		if(root) a.push_back(tr.rt);
		if(a.empty()) return 0;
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
		assert(1<=u&&u<=n);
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
// 需先粘贴 tree/heavy-light-decomposition.cpp。
// 调用 vt.build() 前须先 tr.build()，修改原树后两者均须重建。
