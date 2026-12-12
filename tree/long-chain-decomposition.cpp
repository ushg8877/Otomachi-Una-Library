#ifndef OTOMACHI_TREE_LONG_CHAIN_DECOMPOSITION_CPP
#define OTOMACHI_TREE_LONG_CHAIN_DECOMPOSITION_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/long-chain-decomposition.cpp
//
////////////////////////////////////////////////////////////////
struct LongChain{
	int n=0,m=0,rt=1,tot=0,base=1;
	vector<vector<int>> edg;
	vector<int> ff,dep,siz,len,hson,top,in,out,dfn,ed;

	// 点号与 DFS 序均从 base 开始。根深度为 1，空父亲和空儿子用 base-1 表示。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		base=first;
		assert(1<=_n&&_n<INT_MAX-1);
		n=_n;
		m=tot=0;
		rt=base;
		edg.assign(n+base,{});
		ff.assign(n+base,0);
		dep.assign(n+base,0);
		siz.assign(n+base,0);
		len.assign(n+base,0);
		hson.assign(n+base,0);
		top.assign(n+base,0);
		in.assign(n+base,0);
		out.assign(n+base,0);
		dfn.assign(n+base,0);
		ed.assign(n+base,0);
	}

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

	// 时间、空间均为 O(n)。hson 选择高度最大的儿子，len 按点数计。
	// 根深度为 1，子树 u 对应 [in[u],out[u]]。build() 沿用当前根。
	void build(int root=-1){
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
			len[u]=hson[u]>=base?len[hson[u]]+1:1;
			ed[u]=hson[u]>=base?ed[hson[u]]:u;
			if(p>=base){
				siz[p]+=siz[u];
				if(hson[p]<base||len[u]>len[hson[p]]) hson[p]=u;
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
	}

	// 沿长链下行 k 步，耗时 O(1)，越界返回 base-1。
	int kth_down(int u,int k) const{
		assert(tot==n&&base<=u&&u<n+base);
		if(k<0||k>=len[u]) return base-1;
		return dfn[in[u]+k];
	}
};

// tree/long-chain-decomposition.cpp 结束
/////////////////////////
// 换根或改边后须重新调用 build。

#endif
