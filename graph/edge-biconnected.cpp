#ifndef OTOMACHI_GRAPH_EDGE_BICONNECTED_CPP
#define OTOMACHI_GRAPH_EDGE_BICONNECTED_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/edge-biconnected.cpp
//
////////////////////////////////////////////////////////////////
struct bi_edge{
	int base=1;
	int n=0,top=0,tot=0,scnt=0;
	vector<vector<int>> edg;
	vector<int> low,dfn,stk,bel;

	// 点号与缩点后的分量编号均从 first 开始。scnt 为分量数量。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX);
		n=_n;
		base=first;
		edg.assign(n+base,{});
		low.assign(n+1,0);
		dfn.assign(n+1,0);
		stk.assign(n+1,0);
		bel.assign(n+base,base-1);
		top=tot=scnt=0;
	}

	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base);
		edg[u].push_back(v);
		edg[v].push_back(u);
	}

	// 返回缩点森林；若需原图的桥端点，传入 &bridges，二者顺序一一对应。
	vector<array<int,2>> build(vector<array<int,2>> *bridges=nullptr){
		fill(dfn.begin(),dfn.end(),0);
		top=tot=scnt=0;
		vector<array<int,4>> q;
		q.reserve(n);
		for(int u=base;u<n+base;u++)
			if(!dfn[u]){
				q.push_back({u,-1,0,0});
				low[u]=dfn[u]=++tot;
				stk[++top]=u;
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
							q.push_back({v,x,0,0});
						} else
							low[x]=min(low[x],dfn[v]);
					} else{
						int v=x,parent=p;
						q.pop_back();
						if(parent>=0) low[parent]=min(low[parent],low[v]);
						if(low[v]==dfn[v]){
							scnt++;
							int y;
							do{
								y=stk[top--];
								bel[y]=scnt-1+base;
							} while(y!=v);
						}
					}
				}
			}
		vector<array<int,2>> E;
		if(bridges) bridges->clear();
		if(scnt<=1) return E;
		E.reserve(scnt-1);
		if(bridges) bridges->reserve(scnt-1);
		for(int i=base;i<n+base;i++)
			for(int j:edg[i])
				if(bel[i]<bel[j]){
					E.push_back({bel[i],bel[j]});
					if(bridges) bridges->push_back({i,j});
				}
		return E;
	}
};

// graph/edge-biconnected.cpp 结束
/////////////////////////

#endif
