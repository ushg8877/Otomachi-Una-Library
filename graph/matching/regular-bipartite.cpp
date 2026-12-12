#ifndef OTOMACHI_GRAPH_MATCHING_REGULAR_BIPARTITE_CPP
#define OTOMACHI_GRAPH_MATCHING_REGULAR_BIPARTITE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/matching/regular-bipartite.cpp
//
////////////////////////////////////////////////////////////////
struct Regular_Bipartite{
	struct edge{
		int u,v;
	};

	int base=1;
	int n=0;
	vector<edge> e=vector<edge>(1);

	void set(){
		base=1;
		n=0;
		e.assign(1,{});
	}

	void setN(int _n,int first=1){
		assert(first==0||first==1);
		assert(0<=_n&&_n<INT_MAX/4);
		set();
		n=_n;
		base=first;
		e.resize(base);
	}

	void add_edge(int u,int v){
		assert(base<=min(u,v)&&max(u,v)<n+base&&e.size()+n<INT_MAX/2);
		e.push_back({u,v});
	}

private:
	// 将各点度数为偶数的二分图拆成两份，每个点的度数减半。
	// 负编号 -1-u 表示临时加入的边 (u,u)。
	vector<char> split(const vector<int> &a) const{
		if(a.empty()) return {};
		assert(a.size()<INT_MAX/2);
		int m=a.size();
		vector<int> head(2*n+1,-1),nxt(2*m);
		vector<char> vis(m),col(m);
		for(int i=0;i<m;i++){
			int id=a[i],u=id>=0?e[id].u:-1-id,v=(id>=0?e[id].v:-1-id)+n;
			nxt[i*2]=head[u];
			head[u]=i*2;
			nxt[i*2+1]=head[v];
			head[v]=i*2+1;
		}
		for(int s=base;s<2*n+base;s++){
			int u=s,c=0;
			while(head[u]!=-1){
				int x=head[u];
				head[u]=nxt[x];
				int i=x/2;
				if(vis[i]) continue;
				vis[i]=true;
				col[i]=c;
				c^=1;
				int id=a[i];
				u=x&1?(id>=0?e[id].u:-1-id):(id>=0?e[id].v:-1-id)+n;
			}
			assert(u==s&&!c);
		}
		return col;
	}

	vector<int> perfect(const vector<int> &ids,int d) const{
		ll q=1;
		while(q<(ll)ids.size()) q*=2;
		vector<pair<int,ll>> a;
		a.reserve(ids.size()+n);
		for(int id:ids) a.emplace_back(id,q/d);
		if(q%d)
			for(int u=base;u<n+base;u++) a.emplace_back(-1-u,q%d);
		vector<int> odd;
		odd.reserve(a.size());
		while(q>1){
			odd.clear();
			for(auto [id,w]:a)
				if(w&1) odd.push_back(id);
			auto col=split(odd);
			int c0=0,c1=0;
			for(int i=0;i<(int)odd.size();i++)
				if(odd[i]<0) (col[i]?c1:c0)++;
			int keep=c1<c0,j=0,k=0;
			for(auto [id,w]:a){
				ll v=w/2;
				if(w&1) v+=col[k++]==keep;
				if(v) a[j++]={id,v};
			}
			a.resize(j);
			q/=2;
		}
		vector<int> ans(n+base);
		for(auto [id,w]:a){
			assert(id>=base&&w==1);
			ans[e[id].u]=id;
		}
		assert((int)a.size()==n);
		return ans;
	}

	void divide(vector<int> a,int d,vector<vector<int>> &ans) const{
		if(!d) return;
		if(d==1){
			vector<int> b(n+base);
			for(int id:a) b[e[id].u]=id;
			ans.push_back(move(b));
			return;
		}
		if(d&1){
			ans.push_back(perfect(a,d));
			const auto &b=ans.back();
			a.erase(remove_if(a.begin(),a.end(),[&](int id){return b[e[id].u]==id;}),a.end());
			d--;
		}
		auto col=split(a);
		vector<int> l,r;
		l.reserve(a.size()/2);
		int k=1;
		while(k<=(d-1)/2) k*=2;
		r.reserve(size_t(n)*k);
		for(int i=0;i<(int)a.size();i++) (col[i]?r:l).push_back(a[i]);
		divide(move(l),d/2,ans);
		// 借用已求出的若干组匹配，将另一半的度数补成 2 的幂。
		for(int i=0;i<k-d/2;i++){
			r.insert(r.end(),ans.back().begin()+base,ans.back().end());
			ans.pop_back();
		}
		divide(move(r),k,ans);
	}

public:
	// 返回 d 组完美匹配，每行有 n+base 项。
	// solve()[c][u] 为右侧匹配点，组号 c 从 0 开始，点号 u 和原边编号从 base 开始，默认 1。
	// 时间 O(n+nd·log(nd+1))，空间 O(n+nd)，重边分别计数。
	// solve_ids() 返回原边编号，可区分重边。
	vector<vector<int>> solve_ids() const{
		if(!n) return {};
		vector<int> l(n+1),r(n+1),ids(e.size()-base);
		for(int id=base;id<(int)e.size();id++) l[e[id].u]++,r[e[id].v]++,ids[id-base]=id;
		int d=l[base];
		for(int u=base;u<n+base;u++) assert(l[u]==d&&r[u]==d);
		vector<vector<int>> ans;
		ans.reserve(d);
		divide(move(ids),d,ans);
		return ans;
	}

	vector<vector<int>> solve() const{
		auto ans=solve_ids();
		for(auto &a:ans)
			for(int u=base;u<n+base;u++) a[u]=e[a[u]].v;
		return ans;
	}
};

// graph/matching/regular-bipartite.cpp 结束
/////////////////////////
// 左右两侧点数必须相同，所有点的度数必须相等。

#endif
