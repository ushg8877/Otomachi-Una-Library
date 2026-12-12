#ifndef OTOMACHI_GRAPH_BLOCK_CUT_TREE_CPP
#define OTOMACHI_GRAPH_BLOCK_CUT_TREE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/block-cut-tree.cpp
//
////////////////////////////////////////////////////////////////
struct block_cut{
	int base=1;
	int n=0,tot=0,scc=0,top=0;
	vector<char> inq;
	vector<int> low,dfn,stk,dep,ff;
	vector<vector<int>> edg,tr;
	vector<vector<array<int,2>>> ec;

	// 原点从 first 编号，方点从 first+n 编号。scc 是圆方树总点数。
	// 方点 x 对应的原边在 ec[x-n]，每棵树的根以 first-1 为父亲。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<(INT_MAX-2)/2);
		n=_n;
		base=first;
		low.assign(n+2,0);
		dfn.assign(n+2,0);
		stk.assign(n+2,0);
		inq.assign(n+2,0);
		edg.assign(n+2,{});
		tr.assign(2*n+2,{});
		ec.assign(n+2,{});
		dep.assign(2*n+2,0);
		ff.assign(2*n+2,0);
		tot=scc=top=0;
	}

	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base&&u!=v);
		edg[u].push_back(v);
		edg[v].push_back(u);
	}

	void tarjan(int u,int fa=-1){
		// 栈帧依次记录当前点、父亲、下一条边下标、是否已跳过父边。
		vector<array<int,4>> q{{u,fa,0,0}};
		low[u]=dfn[u]=++tot;
		stk[++top]=u;
		inq[u]=true;
		while(!q.empty()){
			auto &[x,p,i,skip]=q.back();
			if(i<(int)edg[x].size()){
				int v=edg[x][i++];
				if(v==p&&!skip){
					skip=1;
					continue;
				}
				if(!dfn[v]){
					low[v]=dfn[v]=++tot;
					stk[++top]=v;
					inq[v]=true;
					q.push_back({v,x,0,0});
				} else if(inq[v])
					low[x]=min(low[x],dfn[v]);
			} else{
				int v=x,parent=p;
				q.pop_back();
				if(q.empty()) continue;
				low[parent]=min(low[parent],low[v]);
				if(low[v]>=dfn[parent]){
					int c=base+scc++;
					tr[c].reserve(2);
					tr[c].push_back(parent);
					tr[parent].push_back(c);
					int y;
					do{
						y=stk[top--];
						inq[y]=false;
						tr[y].push_back(c);
						tr[c].push_back(y);
					} while(y!=v);
				}
			}
		}
	}

	void dfs(int u,int fa){
		vector<int> q{u};
		ff[u]=fa;
		dep[u]=fa<base?1:dep[fa]+1;
		for(int i=0;i<(int)q.size();i++){
			int x=q[i];
			for(int v:tr[x])
				if(v!=ff[x]){
					ff[v]=x;
					dep[v]=dep[x]+1;
					q.push_back(v);
				}
		}
	}

	// build() 后，原图点连接两个以上点双时是割点。
	bool is_cut(int u) const{
		assert(base<=u&&u<n+base&&tot==n);
		return tr[u].size()>1;
	}

	// with_edges=false 只建圆方树，跳过原边的再次扫描和分组。
	void build(bool with_edges=true){
		fill(dfn.begin(),dfn.end(),0);
		fill(inq.begin(),inq.end(),0);
		fill(dep.begin(),dep.end(),0);
		fill(ff.begin(),ff.end(),base-1);
		for(auto &v:tr) v.clear();
		for(auto &v:ec) v.clear();
		tot=top=0;
		scc=n;
		for(int i=base;i<n+base;i++)
			if(!dfn[i]){
				if(edg[i].empty()){
					low[i]=dfn[i]=++tot;
					dep[i]=1;
					continue;
				}
				tarjan(i);
				dfs(i,base-1);
				inq[i]=false;
				top=0;
			}
		if(!with_edges) return;
		for(int i=base;i<n+base;i++)
			for(int j:edg[i])
				if(i<j){
					int x=ff[i]==ff[j]?ff[i]:(dep[i]>dep[j]?ff[i]:ff[j]);
					assert(n+base<=x&&x<scc+base);
					ec[x-n].push_back({i,j});
				}
	}
};

// graph/block-cut-tree.cpp 结束
/////////////////////////

#endif
