#ifndef OTOMACHI_DATA_STRUCTURE_OFFLINE_CONNECTIVITY_CPP
#define OTOMACHI_DATA_STRUCTURE_OFFLINE_CONNECTIVITY_CPP

// 默认从 0 编号的无向图，允许自环、平行边和交错删除。每次删除仅移除一份。
// cp::OfflineDynamicConnectivity g(3);
// g.add(0,1); int a=g.query(0,1); g.remove(1,0); int b=g.query(0,1);
// auto ans=g.solve(); // ans[a]==true, ans[b]==false
namespace cp{
// 只记录成功合并，按大小合并而不压缩路径。find/merge O(log n)，撤销一次合并 O(1)。
// cp::RollbackDSU d(3); int t=d.snapshot(); d.merge(1,2); d.rollback(t);
template<int Base=0>
class RollbackDSUBase{
	static_assert(Base==0||Base==1);
	std::vector<int> parent;

	struct Change{
		int v,old_v;
	};

	std::vector<Change> history;

public:
	explicit RollbackDSUBase(int n):parent(n,-1){}

	int find(int u) const{
		u-=Base;
		assert(0<=u&&u<int(parent.size()));
		while(parent[u]>=0) u=parent[u];
		return u+Base;
	}

	bool same(int u,int v) const{return find(u)==find(v);}

	int size(int u) const{return -parent[find(u)-Base];}

	int components() const{return int(parent.size()-history.size());}

	int snapshot() const{return int(history.size());}

	bool merge(int u,int v){
		u=find(u)-Base;
		v=find(v)-Base;
		if(u==v) return false;
		if(parent[u]>parent[v]) std::swap(u,v);
		history.push_back({v,parent[v]});
		parent[u]+=parent[v];
		parent[v]=u;
		return true;
	}

	void rollback(int t){
		assert(0<=t&&t<=snapshot());
		while(snapshot()>t){
			auto [v,old_v]=history.back();
			history.pop_back();
			parent[parent[v]]-=old_v;
			parent[v]=old_v;
		}
	}
};

using RollbackDSU=RollbackDSUBase<0>;

// OfflineDynamicConnectivityBase<1> 的点和询问均从 1 编号，solve() 返回值的第 0 项留空。
// 时间轴只记录询问。q 次查询、m 段有效边的求解耗时 O((m log(q+1)+q) log(n+1))。
// solve() 可重复调用，solve(visit) 还允许在每个询问访问只读并查集。
template<int Base=0>
class OfflineDynamicConnectivityBase{
	static_assert(Base==0||Base==1);
	using Edge=std::pair<int,int>;

	struct Active{
		int start=0,count=0;
	};

	struct Interval{
		int l,r;
		Edge edge;
	};

	int n;
	std::map<Edge,Active> active;
	std::vector<Interval> closed;
	std::vector<Edge> queries;

	void check(int u,int v) const{
		assert(Base<=u&&u-Base<n&&Base<=v&&v-Base<n);
		(void)u;
		(void)v;
	}

	Edge edge(int u,int v) const{
		check(u,v);
		return std::minmax(u,v);
	}

public:
	explicit OfflineDynamicConnectivityBase(int n):n(n){assert(n>=0);}

	void add(int u,int v){
		auto &e=active[edge(u,v)];
		// 平行边只在重数从 0 变为 1 时新开一个有效区间。
		if(e.count==0) e.start=int(queries.size());
		++e.count;
	}

	bool remove(int u,int v){
		auto it=active.find(edge(u,v));
		if(it==active.end()) return false;
		auto &e=it->second;
		if(--e.count==0){
			int end=int(queries.size());
			if(e.start<end) closed.push_back({e.start,end,it->first});
			active.erase(it);
		}
		return true;
	}

	int query(int u,int v){
		assert(queries.size()<INT_MAX);
		check(u,v);
		queries.emplace_back(u,v);
		return int(queries.size())-1+Base;
	}

	template<class Visit>
	void solve(Visit &&visit) const{
		int q=int(queries.size());
		if(!q) return;
		std::size_t base=1;
		while(base<queries.size()) base*=2;
		// 两遍扫描线段树覆盖块。先数每个节点上有多少条边，再按原顺序写入连续空间。
		auto distribute=[&](auto emit){
			auto cover=[&](int start,int end,Edge e){
				if(e.first==e.second||start==end) return;
				std::size_t i=base+start,j=base+end;
				int h=63-__builtin_clzll((i-1)^j);
				std::size_t mid=(j>>h)<<h;
				for(;i<mid;i+=i&-i) emit(i>>__builtin_ctzll(i),e);
				for(;j>mid;j&=j-1) emit((j>>__builtin_ctzll(j))-1,e);
			};
			for(const auto &span:closed) cover(span.l,span.r,span.edge);
			for(const auto &[e,state]:active) cover(state.start,q,e);
		};
		std::vector<std::size_t> offset(base*2+1);
		distribute([&](std::size_t i,Edge){++offset[i+1];});
		std::partial_sum(offset.begin(),offset.end(),offset.begin());
		std::vector<Edge> edges(offset.back());
		distribute([&](std::size_t i,Edge e){edges[offset[i]++]=e;});
		RollbackDSUBase<Base> dsu(n);
		auto dfs=[&](auto &&self,std::size_t i) -> void{
			// 离开节点时回到父节点的状态，兄弟区间互不影响。
			int old=dsu.snapshot();
			// 写入后 offset[i] 刚好指向第 i 个节点的末尾。
			for(auto j=offset[i-1];j<offset[i];++j) dsu.merge(edges[j].first,edges[j].second);
			if(i<base){
				self(self,i*2);
				self(self,i*2+1);
			} else if(i-base<queries.size()){
				int t=int(i-base);
				auto [u,v]=queries[t];
				visit(t+Base,u,v,std::as_const(dsu));
			}
			dsu.rollback(old);
		};
		dfs(dfs,1);
	}

	std::vector<bool> solve() const{
		std::vector<bool> result(queries.size()+Base);
		solve([&](int t,int u,int v,const RollbackDSUBase<Base> &dsu){result[t]=dsu.same(u,v);});
		return result;
	}
};
using OfflineDynamicConnectivity=OfflineDynamicConnectivityBase<0>;
} // 命名空间 cp

#endif
