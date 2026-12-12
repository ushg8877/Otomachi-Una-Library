#ifndef OTOMACHI_GRAPH_TWO_SAT_CPP
#define OTOMACHI_GRAPH_TWO_SAT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/two-sat.cpp
//
////////////////////////////////////////////////////////////////
struct two_sat{
	int base=1;
	int tot=0,scnt=0,top=0,n=0;
	vector<int> low,dfn,stk,bel;
	vector<vector<int>> edg;
	vector<char> inq;
	vector<pair<int,int>> q;

	void set(){setN(0);}

	// 变量下标从 first 开始。文字点按每个变量先真后假连续编号。
	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<(INT_MAX-2)/2);
		n=_n;
		base=first;
		low.assign(2*n+2,0);
		dfn.assign(2*n+2,0);
		stk.assign(2*n+2,0);
		bel.assign(2*n+2,0);
		inq.assign(2*n+2,0);
		edg.assign(2*n+2,{});
		tot=scnt=top=0;
		q.clear();
		q.reserve(2*n);
	}

	void tarjan(int u){
		q.clear();
		q.push_back({u,0});
		low[u]=dfn[u]=++tot;
		stk[++top]=u;
		inq[u]=true;
		while(!q.empty()){
			auto &[x,i]=q.back();
			if(i<(int)edg[x].size()){
				int v=edg[x][i++];
				if(!dfn[v]){
					low[v]=dfn[v]=++tot;
					stk[++top]=v;
					inq[v]=true;
					q.push_back({v,0});
				} else if(inq[v])
					low[x]=min(low[x],dfn[v]);
			} else{
				int v=x;
				q.pop_back();
				if(!q.empty()){
					int p=q.back().first;
					low[p]=min(low[p],low[v]);
				}
				if(low[v]==dfn[v]){
					scnt++;
					int y;
					do{
						y=stk[top--];
						inq[y]=false;
						bel[y]=scnt-1+base;
					} while(y!=v);
				}
			}
		}
	}

	int literal(int x,bool value) const{
		assert(base<=x&&x<n+base);
		return 2*x-base+!value;
	}

	vector<int> solve(){
		// 无解时返回空数组。
		// 有解时返回长度为 n+base 的数组，a[i] 为变量 i 的一种可行取值。
		tot=scnt=top=0;
		fill(dfn.begin(),dfn.end(),0);
		for(int i=base;i<2*n+base;i++)
			if(!dfn[i]) tarjan(i);
		vector<int> ans(n+base);
		for(int i=base;i<n+base;i++){
			int x=literal(i,true);
			if(bel[x]==bel[x+1]) return {};
			ans[i]=bel[x]<bel[x+1];
		}
		return ans;
	}

	// 强制变量为 value，或要求 (x=a) 蕴含 (y=b)。
	void force(int x,bool value){edg[literal(x,!value)].push_back(literal(x,value));}

	void imply(int x,bool a,int y,bool b){add(x,!a,y,b);}

	void add(int x1,int o1,int x2,int o2){
		// 子句 (x1=o1) 或 (x2=o2)。
		assert(0<=min(o1,o2)&&max(o1,o2)<=1);
		edg[literal(x1,!o1)].push_back(literal(x2,o2));
		edg[literal(x2,!o2)].push_back(literal(x1,o1));
	}
};

// graph/two-sat.cpp 结束
/////////////////////////

#endif
