// 已内嵌 graph/connectivity/scc.hpp

#ifndef OTOMACHI_GRAPH_BASIC_HPP
#define OTOMACHI_GRAPH_BASIC_HPP

// Graph<> g(n); g.read_wedge(m); auto d=g.bfs(1); auto order=g.dfs_forest().order;
// 外层 Graph 只在接口处换算编号。GraphCore 统一从 0 存储，各算法直接共用邻接表。
// 每条边在 edges 中只存一次，无向图的两条弧共享边号。改图请用建图接口。
template<bool Directed=false>
struct GraphCore{
	using Weight=long long;
	static constexpr Weight INF=LLONG_MAX,NEG_INF=LLONG_MIN;

	struct Edge{
		int u,v;
		Weight w;
	};

	struct Arc{
		int to,id;
		Weight w;
	};

	int n;
	vector<Edge> edges;
	vector<vector<Arc>> adj;
	vector<int> indegree;

	explicit GraphCore(int size=0){resize(size);}

	void resize(int size){
		assert(size>=0);
		n=size;
		edges.clear();
		adj.assign(n,{});
		indegree.assign(n,0);
	}

	void clear(){resize(0);}

	// 预留总边数，不改变已有边编号。
	void reserve_edges(int m){
		assert(m>=0);
		edges.reserve(m);
	}

	int add_edge(int u,int v,Weight w=1){
		assert(0<=u&&u<n&&0<=v&&v<n&&edges.size()<INT_MAX);
		int id=edges.size();
		edges.push_back({u,v,w});
		adj[u].push_back({v,id,w});
		++indegree[v];
		if constexpr(!Directed){
			adj[v].push_back({u,id,w});
			++indegree[u];
		}
		return id;
	}

	int out_deg(int u) const{return (int)adj[u].size();}

	int in_deg(int u) const{return indegree[u];}

	int deg(int u) const{return Directed?in_deg(u)+out_deg(u):out_deg(u);}

private:
	template<bool Weighted,bool Parent>
	void read_edges(int m,int off,istream &in){
		if(m<=0) return;
		size_t first=edges.size();
		assert(size_t(m)<=INT_MAX-first);
		if(first+m>edges.capacity()) edges.reserve(max(first+m,first*2));
		// 一次读入大批边时先统计度数，避免每个点的邻接表多次扩容。
		bool bulk=first==0&&m>=n/2;
		vector<int> count(bulk?n:0);
		for(int i=0;i<m;++i){
			int u,v;
			Weight w=1;
			in>>u;
			u-=off;
			if constexpr(Parent)
				v=i+1;
			else{
				in>>v;
				v-=off;
			}
			if constexpr(Weighted) in>>w;
			if(!bulk){
				add_edge(u,v,w);
				continue;
			}
			assert(0<=u&&u<n&&0<=v&&v<n);
			edges.push_back({u,v,w});
			++count[u];
			++indegree[v];
			if constexpr(!Directed){
				++count[v];
				++indegree[u];
			}
		}
		if(!bulk) return;
		for(int u=0;u<n;++u)
			if(count[u]) adj[u].reserve(adj[u].size()+count[u]);
		for(int id=int(first);id<int(edges.size());++id){
			auto [u,v,w]=edges[id];
			adj[u].push_back({v,id,w});
			if constexpr(!Directed) adj[v].push_back({u,id,w});
		}
	}

public:
	// 从流中追加边。父亲数组读 n-1 项，依次给内部点 1..n-1 加 父 -> 子。
	void read_edge(int m,int off=1,istream &in=cin){read_edges<false,false>(m,off,in);}

	void read_wedge(int m,int off=1,istream &in=cin){read_edges<true,false>(m,off,in);}

	void read_fa(int off=1,istream &in=cin){read_edges<false,true>(n-1,off,in);}

	void read_wfa(int off=1,istream &in=cin){read_edges<true,true>(n-1,off,in);}

	// 最短路。无权距离不可达为 -1；带权距离用 INF / NEG_INF 表示不可达 / 负无穷。
	// 所有要返回的有限距离、生成树权重均须严格位于 (LLONG_MIN, LLONG_MAX)。
	static Weight finite(__int128 x){
		if(x<=NEG_INF||x>=INF) throw overflow_error("GraphCore weight out of range");
		return (Weight)x;
	}

	vector<int> multi_bfs(const vector<int> &sources) const{
		vector<int> d(n,-1),q;
		q.reserve(n);
		for(int s:sources)
			if(d.at(s)==-1){
				d[s]=0;
				q.push_back(s);
			}
		for(size_t i=0;i<q.size();++i)
			for(auto a:adj[q[i]])
				if(d[a.to]==-1){
					d[a.to]=d[q[i]]+1;
					q.push_back(a.to);
				}
		return d;
	}

	vector<int> bfs(int s) const{return multi_bfs({s});}

	// 连通性。按邻接表顺序建 DFS 森林，u 的子树占 order[tin[u]..end[u])。
	struct DfsForest{
		vector<int> order,finish,tin,end,parent,parent_edge;
	};

	DfsForest dfs_forest(int start=-1) const{
		DfsForest d;
		d.tin.assign(n,-1);
		d.end.resize(n);
		d.parent.assign(n,-1);
		d.parent_edge.assign(n,-1);
		d.order.reserve(n);
		d.finish.reserve(n);
		vector<int> stack,next(n);
		stack.reserve(n);
		auto enter=[&](int u){
			d.tin[u]=(int)d.order.size();
			d.order.push_back(u);
			stack.push_back(u);
		};
		for(int r=start<0?0:start;r<(start<0?n:start+1);++r){
			if(d.tin[r]!=-1) continue;
			enter(r);
			while(!stack.empty()){
				int u=stack.back();
				if(next[u]==(int)adj[u].size()){
					d.finish.push_back(u);
					d.end[u]=(int)d.order.size();
					stack.pop_back();
					continue;
				}
				auto a=adj[u][next[u]++];
				if(d.tin[a.to]!=-1) continue;
				d.parent[a.to]=u;
				d.parent_edge[a.to]=a.id;
				enter(a.to);
			}
		}
		return d;
	}

	struct UnionFind{
		vector<int> p;

		explicit UnionFind(int n):p(n,-1){}

		int find(int x){
			while(p[x]>=0){
				if(p[p[x]]<0) return p[x];
				x=p[x]=p[p[x]];
			}
			return x;
		}

		bool join(int x,int y){
			x=find(x);
			y=find(y);
			if(x==y) return false;
			if(p[x]>p[y]) swap(x,y);
			p[x]+=p[y];
			p[y]=x;
			return true;
		}
	};

	// 分量编号从 0 连续递增。有向图返回弱连通分量。
	vector<int> connected_components() const{
		// 忽略方向后直接顺序扫描边表。按各分量中最小点号依次编号。
		UnionFind dsu(n);
		int remaining=n;
		for(auto e:edges)
			if(dsu.join(e.u,e.v)&&--remaining==1) return vector<int>(n);
		vector<int> id(n),label(n,-1);
		int count=0;
		for(int u=0;u<n;++u){
			int r=dsu.find(u);
			if(label[r]<0) label[r]=count++;
			id[u]=label[r];
		}
		return id;
	}

	// 扩展 graph/flow/cost-flow.hpp graph/matching/bipartite.hpp graph/matching/blossom.hpp
	using FlowCost=__int128;
	// 扩展 graph/mst/extra.hpp graph/paths/shortest.hpp
	static constexpr __int128 BIG=(__int128)1<<120;
	// 扩展 graph/flow/max-flow.hpp graph/flow/cost-flow.hpp
	void check_flow_st(int s,int t) const{assert(0<=s&&s<n&&0<=t&&t<n&&s!=t);}

	// 扩展 graph/transform.hpp
	void read_matrix(Weight no_edge=0,istream &in=cin);
	void read_grid(int h,int w,int dirs=4,char wall='#',istream &in=cin);
	GraphCore reverse() const;
	GraphCore<false> to_undirected() const;
	GraphCore complement() const;

	// 扩展 graph/topo.hpp
	vector<int> kahn(int order) const;
	vector<int> topo_sort() const;
	vector<int> lex_min_topo_sort() const;
	vector<int> lex_max_topo_sort() const;
	bool is_dag() const;

	// 扩展 graph/paths/dijkstra.hpp
	vector<Weight> zero_one_bfs(int s) const;
	struct Paths;

private:
	struct DistanceQueue;
	template<bool Record>
	Paths run_dijkstra(int s,int skip=-1) const;

public:
	Paths dijkstra_paths(int s,int skip=-1) const;
	vector<Weight> dijkstra(int s) const;

	// 扩展 graph/paths/shortest.hpp
	Paths pack_paths(const vector<__int128> &dist,vector<int> parent,const vector<char> &unbounded) const;
	Paths bellman_ford(int s) const;
	Paths spfa(int s) const;
	Paths weighted_paths(int s) const;
	vector<int> get_path(int s,int t) const;
	vector<vector<Weight>> floyd() const;
	optional<vector<Weight>> diff_constraints() const;
	optional<vector<vector<Weight>>> johnson() const;
	optional<GraphCore<true>> shortest_path_dag(int s) const;
	optional<Weight> min_cycle() const;
	vector<Weight> k_shortest_paths(int s,int t,int k) const;

	// 扩展 graph/mst/forest.hpp
	struct Forest;
	vector<int> edge_order() const;
	Forest mst_kruskal() const;
	Forest mst_prim() const;
	Forest mst_boruvka() const;

	// 扩展 graph/mst/extra.hpp
	optional<Weight> second_mst() const;
	struct Reconstruction;
	Reconstruction kruskal_rebuild_tree() const;
	int count_spanning_trees(int mod=1000000007) const;

	// 扩展 graph/mst/arborescence.hpp
	struct Arborescence;
	optional<Arborescence> directed_mst(int root) const;

	// 扩展 graph/mst/steiner.hpp
	Weight steiner_tree(vector<int> terminals) const;

	// 扩展 graph/paths/trails.hpp
	vector<int> euler_path(bool circuit=false) const;
	vector<int> euler_circuit() const;
	bool is_eulerian() const;
	bool is_semi_eulerian() const;
	vector<int> hamilton_path(bool circuit=false) const;

	// 扩展 graph/connectivity/scc.hpp
	vector<int> scc() const;
	bool is_connected(bool strong=false) const;
	GraphCore<true> condense_scc() const;
	void add_clause(int a,int b);
	optional<vector<int>> two_sat() const;
	bool is_forest() const;
	bool is_tree() const;
	vector<int> find_cycle() const;
	bool has_cycle() const;

	// 扩展 graph/connectivity/bipartite.hpp
	pair<vector<int>,vector<int>> bipartition() const;
	vector<int> get_bipartite_color() const;
	bool is_bipartite() const;
	vector<int> find_odd_cycle() const;

	// 扩展 graph/connectivity/lowlink.hpp
	struct LowLink;
	LowLink low_link(bool collect_blocks=true) const;
	vector<int> bridges() const;
	vector<int> articulation_points() const;
	vector<vector<int>> vbcc() const;
	bool is_biconnected() const;
	bool is_edge_biconnected() const;
	vector<int> ebcc() const;
	GraphCore<false> condense_ebcc() const;
	GraphCore<false> build_block_cut_tree() const;
	optional<vector<vector<int>>> ear_decomposition() const;

	// 扩展 graph/connectivity/dominator.hpp
	vector<int> build_dominator_tree(int s) const;

	// 扩展 graph/special.hpp
	vector<vector<int>> simple_neighbors() const;
	optional<vector<int>> chordal_peo() const;
	bool is_chordal() const;
	bool is_functional() const;
	struct FunctionalDecomposition;
	optional<FunctionalDecomposition> decompose_functional_graph() const;

private:
	struct SimpleAdj;

public:
	long long count_triangles() const;
	long long count_4_cycles() const;
	vector<vector<unsigned long long>> transitive_closure() const;

	// 扩展 graph/flow/max-flow.hpp
private:
	struct CutNetwork;

public:
	long long max_flow(int s,int t) const;
	pair<long long,vector<char>> min_cut(int s,int t) const;

	// 扩展 graph/flow/cost-flow.hpp
	struct Residual;
	Residual capacity_network() const;
	struct BoundedFlow;
	optional<BoundedFlow> solve_bounds(
	    const vector<long long> &lower,const vector<long long> &cost,int s,int t,int sign) const;
	optional<BoundedFlow> bounded_feasible_flow(const vector<long long> &lower) const;
	optional<BoundedFlow> bounded_max_flow(int s,int t,const vector<long long> &lower) const;
	optional<BoundedFlow> bounded_min_flow(int s,int t,const vector<long long> &lower) const;
	optional<BoundedFlow> bounded_mcmf(const vector<long long> &lower,const vector<long long> &cost) const;
	vector<pair<long long,FlowCost>> min_cost_slope(
	    int s,int t,const vector<long long> &cost,long long limit=LLONG_MAX) const;
	pair<long long,FlowCost> min_cost_max_flow(
	    int s,int t,const vector<long long> &cost,long long limit=LLONG_MAX) const;

	// 扩展 graph/flow/cut.hpp
	GraphCore<false> gomory_hu_tree() const;
	pair<long long,vector<char>> global_min_cut() const;

	// 扩展 graph/matching/bipartite.hpp
	vector<int> matching_colors() const;
	vector<int> bipartite_matching() const;

private:
	vector<int> match_by_color(const vector<int> &color) const;

public:
	vector<int> bipartite_min_vertex_cover() const;
	vector<int> bipartite_max_independent_set() const;
	optional<pair<FlowCost,vector<int>>> km_matching() const;

	// 扩展 graph/matching/blossom.hpp
	vector<int> general_matching() const;
	struct WeightedBlossom;
	pair<FlowCost,vector<int>> general_weighted_matching() const;

	// 扩展 graph/matching/clique.hpp
	vector<int> max_clique() const;
	vector<int> max_independent_set() const;
	// 扩展结束
};


// Graph<> g(n) 的点、边从 1 开始，Graph<true,0> g(n) 建从 0 开始的有向图。
// g.add_edge(u,v,w); for(auto [v,id,w]:g[u]) ...; auto e=g.edge(id);
// 按点查询的结果可直接取 d[u]；路径、边表、费用和流量数组按顺序紧凑存储。
// 底层 adj、edges、indegree 始终从 0 存储，便于直接交给其他数组算法。
template<bool Directed=false,int Base=1>
struct Graph:GraphCore<Directed>{
	static_assert(Base==0||Base==1);
	static constexpr int base=Base;
	using Core=GraphCore<Directed>;
	using typename Core::Arc;
	using typename Core::Edge;
	using typename Core::Weight;
	using Core::Core;
	Graph(Core &&g):Core(move(g)){}

	// 不复制邻接表。解引用时只平移两个编号，边权不变。
	struct Neighbors{
		const vector<Arc> &a;
		struct Iterator{
			typename vector<Arc>::const_iterator it;
			Arc operator*() const{return {it->to+Base,it->id+Base,it->w};}
			Iterator &operator++(){++it;return *this;}
			bool operator!=(const Iterator &o) const{return it!=o.it;}
		};
		Iterator begin() const{return {a.begin()};}
		Iterator end() const{return {a.end()};}
		int size() const{return (int)a.size();}
		Arc operator[](int i) const{return *Iterator{a.begin()+i};}
	};

	int size() const{return this->n+Base;}
	Neighbors operator[](int u) const{return {this->adj[u-Base]};}
	Edge edge(int id) const{
		auto e=this->edges[id-Base];
		return {e.u+Base,e.v+Base,e.w};
	}

	int add_edge(int u,int v,Weight w=1){return Core::add_edge(u-Base,v-Base,w)+Base;}
	int out_deg(int u) const{return Core::out_deg(u-Base);}
	int in_deg(int u) const{return Core::in_deg(u-Base);}
	int deg(int u) const{return Core::deg(u-Base);}

	// off 是输入的起点，缺省与当前图一致。
	void read_edge(int m,int off=Base,istream &in=cin){Core::read_edge(m,off,in);}
	void read_wedge(int m,int off=Base,istream &in=cin){Core::read_wedge(m,off,in);}
	void read_fa(int off=Base,istream &in=cin){Core::read_fa(off,in);}
	void read_wfa(int off=Base,istream &in=cin){Core::read_wfa(off,in);}

private:
	static int raw(int u){return u<0?u:u-Base;}
	static void shift(vector<int> &a){
		if constexpr(Base)
			for(int &x:a)
				if(x>=0) ++x;
	}
	static vector<int> labels(vector<int> a){
		shift(a);
		return a;
	}

	template<class T>
	static void pad(vector<T> &a){
		if constexpr(Base)
			if(!a.empty()) a.insert(a.begin(),T{});
	}

	template<class T>
	static vector<T> table(vector<T> a){
		pad(a);
		return a;
	}

	static vector<int> label_table(vector<int> a){
		shift(a);
		pad(a);
		return a;
	}

public:
	auto bfs(int s) const{return table(Core::bfs(s-Base));}
	auto multi_bfs(const vector<int> &sources) const{
		if constexpr(!Base) return Core::multi_bfs(sources);
		auto v=sources;
		for(int &x:v) x-=Base;
		return table(Core::multi_bfs(v));
	}
	auto connected_components() const{return label_table(Core::connected_components());}
	auto dfs_forest(int start=-1) const{
		auto d=Core::dfs_forest(raw(start));
		shift(d.order);
		shift(d.finish);
		shift(d.parent);
		shift(d.parent_edge);
		pad(d.parent);
		pad(d.parent_edge);
		pad(d.tin);
		pad(d.end);
		return d;
	}

	// 扩展 graph/transform.hpp
	auto reverse() const{return Graph<Directed,Base>(Core::reverse());}
	auto to_undirected() const{return Graph<false,Base>(Core::to_undirected());}
	auto complement() const{return Graph<Directed,Base>(Core::complement());}

	// 扩展 graph/topo.hpp
	auto kahn(int order) const{return labels(Core::kahn(order));}
	auto topo_sort() const{return labels(Core::topo_sort());}
	auto lex_min_topo_sort() const{return labels(Core::lex_min_topo_sort());}
	auto lex_max_topo_sort() const{return labels(Core::lex_max_topo_sort());}

	// 扩展 graph/paths/dijkstra.hpp
	auto zero_one_bfs(int s) const{return table(Core::zero_one_bfs(s-Base));}
	auto dijkstra(int s) const{return table(Core::dijkstra(s-Base));}
	auto dijkstra_paths(int s,int skip=-1) const;

	// 扩展 graph/paths/shortest.hpp
	auto bellman_ford(int s) const;
	auto spfa(int s) const;
	auto weighted_paths(int s) const;
	auto get_path(int s,int t) const{return labels(Core::get_path(s-Base,t-Base));}
	auto floyd() const;
	auto johnson() const;
	auto diff_constraints() const;
	auto shortest_path_dag(int s) const{return optional<Graph<true,Base>>(Core::shortest_path_dag(s-Base));}
	auto k_shortest_paths(int s,int t,int k) const{return Core::k_shortest_paths(s-Base,t-Base,k);}

	// 扩展 graph/mst/forest.hpp
	auto edge_order() const{return labels(Core::edge_order());}
	auto mst_kruskal() const;
	auto mst_prim() const;
	auto mst_boruvka() const;

	// 扩展 graph/mst/extra.hpp
	auto kruskal_rebuild_tree() const;

	// 扩展 graph/mst/arborescence.hpp
	auto directed_mst(int root) const;

	// 扩展 graph/mst/steiner.hpp
	auto steiner_tree(vector<int> terminals) const;

	// 扩展 graph/paths/trails.hpp
	auto euler_path(bool circuit=false) const{return labels(Core::euler_path(circuit));}
	auto hamilton_path(bool circuit=false) const{return labels(Core::hamilton_path(circuit));}
	auto euler_circuit() const{return labels(Core::euler_circuit());}

	// 扩展 graph/connectivity/scc.hpp
	auto scc() const{return label_table(Core::scc());}
	auto condense_scc() const{return Graph<true,Base>(Core::condense_scc());}
	auto add_clause(int a,int b){Core::add_clause(a-Base,b-Base);}
	auto two_sat() const;
	auto find_cycle() const{return labels(Core::find_cycle());}

	// 扩展 graph/connectivity/bipartite.hpp
	auto bipartition() const;
	auto get_bipartite_color() const{return table(Core::get_bipartite_color());}
	auto find_odd_cycle() const{return labels(Core::find_odd_cycle());}

	// 扩展 graph/connectivity/lowlink.hpp
	auto low_link(bool collect_blocks=true) const;
	auto bridges() const{return labels(Core::bridges());}
	auto articulation_points() const{return labels(Core::articulation_points());}
	auto vbcc() const{return low_link().blocks;}
	auto ebcc() const{return label_table(Core::ebcc());}
	auto condense_ebcc() const{return Graph<false,Base>(Core::condense_ebcc());}
	auto build_block_cut_tree() const{return Graph<false,Base>(Core::build_block_cut_tree());}
	auto ear_decomposition() const;

	// 扩展 graph/connectivity/dominator.hpp
	auto build_dominator_tree(int s) const{return label_table(Core::build_dominator_tree(s-Base));}

	// 扩展 graph/special.hpp
	auto simple_neighbors() const;
	auto chordal_peo() const;
	auto decompose_functional_graph() const;
	auto transitive_closure() const;

	// 扩展 graph/flow/max-flow.hpp
	auto max_flow(int s,int t) const{return Core::max_flow(s-Base,t-Base);}
	auto min_cut(int s,int t) const;

	// 扩展 graph/flow/cost-flow.hpp
	auto bounded_max_flow(int s,int t,const vector<long long> &lower) const;
	auto bounded_min_flow(int s,int t,const vector<long long> &lower) const;
	auto min_cost_slope(int s,int t,const vector<long long> &cost,long long limit=LLONG_MAX) const;
	auto min_cost_max_flow(int s,int t,const vector<long long> &cost,long long limit=LLONG_MAX) const;

	// 扩展 graph/flow/cut.hpp
	auto gomory_hu_tree() const{return Graph<false,Base>(Core::gomory_hu_tree());}
	auto global_min_cut() const;

	// 扩展 graph/matching/bipartite.hpp
	auto matching_colors() const{return table(Core::matching_colors());}
	auto bipartite_matching() const{return label_table(Core::bipartite_matching());}
	auto bipartite_min_vertex_cover() const{return labels(Core::bipartite_min_vertex_cover());}
	auto bipartite_max_independent_set() const{return labels(Core::bipartite_max_independent_set());}
	auto km_matching() const;

	// 扩展 graph/matching/blossom.hpp
	auto general_matching() const{return label_table(Core::general_matching());}
	auto general_weighted_matching() const;

	// 扩展 graph/matching/clique.hpp
	auto max_clique() const{return labels(Core::max_clique());}
	auto max_independent_set() const{return labels(Core::max_independent_set());}
	// 扩展结束
};

#endif

#ifndef OTOMACHI_GRAPH_TOPO_HPP
#define OTOMACHI_GRAPH_TOPO_HPP

// 拓扑序。普通版本用队列，字典序版本用堆。
// Kahn 拓扑序。有环返回空序列；普通版本 O(n+m)，字典序版本 O(m+n log n)。
template<bool Directed>
auto GraphCore<Directed>::kahn(int order) const -> vector<int>{
	static_assert(Directed,"topological sorting needs a directed graph");
	vector<int> d=indegree,result,q;
	result.reserve(n);
	if(!order){
		// 普通拓扑序的输出数组本身就是队列。
		for(int u=0;u<n;++u)
			if(!d[u]) result.push_back(u);
		for(size_t i=0;i<result.size();++i)
			for(auto a:adj[result[i]])
				if(--d[a.to]==0) result.push_back(a.to);
		if((int)result.size()<n) result.clear();
		return result;
	}
	auto cmp=[order](int u,int v){
		return order<0?u>v:u<v;
	};
	auto push=[&](int u){
		q.push_back(u);
		push_heap(q.begin(),q.end(),cmp);
	};
	for(int u=0;u<n;++u)
		if(!d[u]) push(u);
	while(!q.empty()){
		pop_heap(q.begin(),q.end(),cmp);
		int u=q.back();
		q.pop_back();
		result.push_back(u);
		for(auto a:adj[u])
			if(--d[a.to]==0) push(a.to);
	}
	if((int)result.size()<n) result.clear();
	return result;
}

template<bool Directed>
auto GraphCore<Directed>::topo_sort() const -> vector<int>{
	return kahn(0);
}

template<bool Directed>
auto GraphCore<Directed>::lex_min_topo_sort() const -> vector<int>{
	return kahn(-1);
}

template<bool Directed>
auto GraphCore<Directed>::lex_max_topo_sort() const -> vector<int>{
	return kahn(1);
}

template<bool Directed>
auto GraphCore<Directed>::is_dag() const -> bool{
	if constexpr(Directed)
		return (int)topo_sort().size()==n;
	else
		return false;
}

#endif

#ifndef OTOMACHI_GRAPH_CONNECTIVITY_SCC_HPP
#define OTOMACHI_GRAPH_CONNECTIVITY_SCC_HPP

// 强连通分量、缩点、布尔可满足性与环。
// 迭代 Tarjan，O(n+m) 时间，O(n) 辅助空间。跨分量边 u -> v 满足 id[u] < id[v]。
template<bool Directed>
auto GraphCore<Directed>::scc() const -> vector<int>{
	if constexpr(!Directed) return connected_components();
	vector<int> dfn(n,-1),low(n),id(n),component_stack;
	component_stack.reserve(n);

	struct Frame{
		int u,next;
	};

	vector<Frame> dfs_stack;
	dfs_stack.reserve(n);
	int timer=0,count=0;
	auto enter=[&](int u){
		dfn[u]=low[u]=timer++;
		component_stack.push_back(u);
		dfs_stack.push_back({u,0});
	};
	for(int s=0;s<n;++s)
		if(dfn[s]<0){
			enter(s);
			while(!dfs_stack.empty()){
				int u=dfs_stack.back().u;
				// 已经出栈的点将 dfn 置为 n，遇到它时自然不会减小 low。
				int &i=dfs_stack.back().next;
				if(i<(int)adj[u].size()){
					int v=adj[u][i++].to;
					if(dfn[v]<0)
						enter(v);
					else
						low[u]=min(low[u],dfn[v]);
					continue;
				}
				dfs_stack.pop_back();
				if(!dfs_stack.empty()){
					int p=dfs_stack.back().u;
					low[p]=min(low[p],low[u]);
				}
				if(low[u]!=dfn[u]) continue;
				int v;
				do{
					v=component_stack.back();
					component_stack.pop_back();
					dfn[v]=n;
					id[v]=count;
				} while(v!=u);
				++count;
			}
		}
	for(int &c:id) c=count-1-c;
	return id;
}

// 空图无连通分量，返回 false。有向图传 strong=true 检查强连通。
template<bool Directed>
auto GraphCore<Directed>::is_connected(bool strong) const -> bool{
	if(!n) return false;
	auto id=Directed&&strong?scc():connected_components();
	return *max_element(id.begin(),id.end())==0;
}

// 缩点后编号与 scc() 一致，保留分量间的平行边及边权。
template<bool Directed>
auto GraphCore<Directed>::condense_scc() const -> GraphCore<true>{
	auto id=scc();
	GraphCore<true> dag(n?1+*max_element(id.begin(),id.end()):0);
	if(dag.n<2) return dag;
	for(auto e:edges)
		if(id[e.u]!=id[e.v]) dag.add_edge(id[e.u],id[e.v],e.w);
	return dag;
}

// 2-SAT 蕴含图有 2*k 个点，第 i 个变量（从 0 数）的假、真文字依次是 Base+2*i、Base+2*i+1。
// 加入子句 (a 或 b)，a、b 均使用上述文字编号。
template<bool Directed>
auto GraphCore<Directed>::add_clause(int a,int b) -> void{
	static_assert(Directed,"2-SAT requires a directed implication graph");
	add_edge(a^1,b);
	add_edge(b^1,a);
}

// O(n+m)。有解返回每个变量的 0/1 取值，无解返回 nullopt。
template<bool Directed>
auto GraphCore<Directed>::two_sat() const -> optional<vector<int>>{
	static_assert(Directed,"2-SAT requires a directed implication graph");
	assert(n%2==0);
	auto id=scc();
	vector<int> value(n/2);
	for(int i=0;i<n;i+=2){
		if(id[i]==id[i+1]) return nullopt;
		value[i/2]=id[i]<id[i+1];
	}
	return value;
}

// 忽略边的方向，按保留自环和重边的无向图判断。O(n+m)。
template<bool Directed>
auto GraphCore<Directed>::is_forest() const -> bool{
	if(n&&edges.size()>=size_t(n)) return false;
	UnionFind dsu(n);
	for(auto e:edges)
		if(!dsu.join(e.u,e.v)) return false;
	return true;
}

template<bool Directed>
auto GraphCore<Directed>::is_tree() const -> bool{
	return n&&edges.size()==size_t(n-1)&&is_connected();
}

// 环以首尾相同的点序列表示，自环返回 {u,u}。O(n+m)。
template<bool Directed>
auto GraphCore<Directed>::find_cycle() const -> vector<int>{
	auto d=dfs_forest();
	for(int u:d.order)
		for(auto a:adj[u]){
			if(!Directed&&a.id==d.parent_edge[u]) continue;
			int v=a.to;
			if(d.tin[v]>d.tin[u]||d.tin[u]>=d.end[v]) continue;
			vector<int> cycle{u};
			while(cycle.back()!=v) cycle.push_back(d.parent[cycle.back()]);
			std::reverse(cycle.begin(),cycle.end());
			cycle.push_back(v);
			return cycle;
		}
	return {};
}

template<bool Directed>
auto GraphCore<Directed>::has_cycle() const -> bool{
	if constexpr(Directed) return !is_dag();
	return !is_forest();
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::two_sat() const{
	auto v=Core::two_sat();
	if(v) pad(*v);
	return v;
}

#endif

#ifndef OTOMACHI_GRAPH_CONNECTIVITY_LOWLINK_HPP
#define OTOMACHI_GRAPH_CONNECTIVITY_LOWLINK_HPP

// 割点、桥、双连通分量、圆方树和耳分解。
// 无向图 low-link，O(n+m)。按边编号识别父边，支持重边。
// 自环不影响点双分量，孤点各自构成单点分量。bridges 存原边编号。
template<bool Directed>
struct GraphCore<Directed>::LowLink{
	vector<int> bridges,cuts;
	vector<vector<int>> blocks;
};

// 仅求桥或割点时跳过点双列表的构造，链形图可省去 n-1 次小块分配。
template<bool Directed>
auto GraphCore<Directed>::low_link(bool collect_blocks) const -> LowLink{
	static_assert(!Directed,"low-link requires an undirected graph");
	LowLink result;
	vector<int> tin(n,-1),low(n),order;
	vector<char> cut(n);
	if(collect_blocks) order.reserve(n);
	vector<int> parent(collect_blocks?n:0,-1);

	// 栈中保留当前点、来边编号和下一条出边的下标。退栈时立即更新父亲。
	struct Frame{
		int u,edge,next;
	};

	vector<Frame> st;
	st.reserve(n);
	int time=0;
	auto enter=[&](int u,int edge){
		tin[u]=low[u]=time++;
		if(collect_blocks) order.push_back(u);
		st.push_back({u,edge,0});
	};
	for(int root=0;root<n;++root){
		if(tin[root]>=0) continue;
		int children=0;
		enter(root,-1);
		while(!st.empty()){
			int u=st.back().u,edge=st.back().edge;
			int &i=st.back().next;
			if(i<(int)adj[u].size()){
				auto a=adj[u][i++];
				if(a.id==edge) continue;
				int v=a.to;
				if(tin[v]<0){
					children+=(u==root);
					if(collect_blocks) parent[v]=u;
					enter(v,a.id);
				} else
					low[u]=min(low[u],tin[v]);
				continue;
			}
			st.pop_back();
			if(st.empty()) break;
			int p=st.back().u;
			low[p]=min(low[p],low[u]);
			if(low[u]>tin[p]) result.bridges.push_back(edge);
			if(low[u]>=tin[p]) cut[p]=true;
		}
		cut[root]=children>=2;
		if(collect_blocks&&!children) parent[root]=root;
	}
	// 进入顺序与点双编号一致。low 已完成使命，可原地改存分量编号。
	for(int u:order){
		int p=parent[u];
		if(p<0) continue;
		if(p==u){
			result.blocks.push_back({u});
		} else if(low[u]>=tin[p]){
			low[u]=(int)result.blocks.size();
			result.blocks.push_back({p,u});
		} else{
			low[u]=low[p];
			result.blocks[low[u]].push_back(u);
		}
	}
	for(int u=0;u<n;++u)
		if(cut[u]) result.cuts.push_back(u);
	return result;
}

template<bool Directed>
auto GraphCore<Directed>::bridges() const -> vector<int>{
	return low_link(false).bridges;
}

template<bool Directed>
auto GraphCore<Directed>::articulation_points() const -> vector<int>{
	return low_link(false).cuts;
}

template<bool Directed>
auto GraphCore<Directed>::vbcc() const -> vector<vector<int>>{
	return low_link().blocks;
}

// 点双连通要求至少三个点；单个点构成无桥连通图。
template<bool Directed>
auto GraphCore<Directed>::is_biconnected() const -> bool{
	return n>=3&&is_connected()&&articulation_points().empty();
}

template<bool Directed>
auto GraphCore<Directed>::is_edge_biconnected() const -> bool{
	return is_connected()&&bridges().empty();
}

template<bool Directed>
auto GraphCore<Directed>::ebcc() const -> vector<int>{
	vector<char> bridge(edges.size());
	for(int e:bridges()) bridge[e]=true;
	vector<int> id(n,-1),stack;
	int count=0;
	for(int r=0;r<n;++r)
		if(id[r]<0){
			id[r]=count++;
			stack.push_back(r);
			while(!stack.empty()){
				int u=stack.back();
				stack.pop_back();
				for(auto a:adj[u])
					if(!bridge[a.id]&&id[a.to]<0){
						id[a.to]=id[r];
						stack.push_back(a.to);
					}
			}
		}
	return id;
}

template<bool Directed>
auto GraphCore<Directed>::condense_ebcc() const -> GraphCore<false>{
	auto id=ebcc();
	GraphCore<false> forest(n?1+*max_element(id.begin(),id.end()):0);
	for(auto e:edges)
		if(id[e.u]!=id[e.v]) forest.add_edge(id[e.u],id[e.v],e.w);
	return forest;
}

// 圆点是原图的点，方点 Base+n+i 对应 vbcc()[i]。包含单点分量的方点。
template<bool Directed>
auto GraphCore<Directed>::build_block_cut_tree() const -> GraphCore<false>{
	auto blocks=vbcc();
	GraphCore<false> forest(n+(int)blocks.size());
	forest.edges.reserve(n+blocks.size());
	for(int i=0;i<(int)blocks.size();++i){
		forest.adj[n+i].reserve(blocks[i].size());
		for(int u:blocks[i]) forest.add_edge(n+i,u);
	}
	return forest;
}

// 点双连通无向图的开耳分解，O(n+m)。每只耳用经过的点序列表示。
// 首只耳是环，随后每只耳的两个端点均已出现。忽略自环，无解返回 nullopt。
template<bool Directed>
auto GraphCore<Directed>::ear_decomposition() const -> optional<vector<vector<int>>>{
	if(!is_biconnected()) return nullopt;
	auto d=dfs_forest();
	vector<char> used(n);
	vector<vector<int>> ears;
	for(int u:d.order){
		used[u]=true;
		for(auto a:adj[u]){
			int v=a.to;
			if(d.tin[v]<=d.tin[u]||a.id==d.parent_edge[v]) continue;
			vector<int> ear{u,v};
			while(!used[v]){
				used[v]=true;
				v=d.parent[v];
				ear.push_back(v);
			}
			ears.push_back(std::move(ear));
		}
	}
	return ears;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::low_link(bool collect_blocks) const{
	auto r=Core::low_link(collect_blocks);
	shift(r.bridges);
	shift(r.cuts);
	if constexpr(Base)
		for(auto &b:r.blocks) shift(b);
	return r;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::ear_decomposition() const{
	auto e=Core::ear_decomposition();
	if constexpr(Base)
		if(e)
			for(auto &v:*e) shift(v);
	return e;
}

#endif
