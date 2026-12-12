// 已内嵌 graph/basic.hpp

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

#ifndef OTOMACHI_GRAPH_FLOW_COST_FLOW_HPP
#define OTOMACHI_GRAPH_FLOW_COST_FLOW_HPP

// 有向图的上下界流和费用流。按原始边号传入费用和下界，每次从头求解，费用用 __int128。
// 相邻两个弧编号互为反向，推流时只改这一对弧，二者的容量和保持不变。
template<bool Directed>
struct GraphCore<Directed>::Residual{
	struct RArc{
		int to;
		long long cap;
		FlowCost cost;
	};

	vector<RArc> a;
	vector<vector<int>> out;

	explicit Residual(int n):out(n){}

	int add(int u,int v,long long cap,FlowCost cost=0){
		assert(cap>=0);
		int id=(int)a.size();
		out[u].push_back(id);
		a.push_back({v,cap,cost});
		out[v].push_back(id+1);
		a.push_back({u,0,-cost});
		return id;
	}

	void push(int id,long long f){
		a[id].cap-=f;
		a[id^1].cap+=f;
	}

	vector<char> reachable(int s) const{
		vector<char> seen(out.size());
		vector<int> q{s};
		seen[s]=true;
		for(size_t i=0;i<q.size();++i)
			for(int id:out[q[i]]){
				int v=a[id].to;
				if(a[id].cap&&!seen[v]) seen[v]=true,q.push_back(v);
			}
		return seen;
	}

	// 非递归 Dinic，O(V^2 E)。
	long long dinic(int s,int t,long long limit=LLONG_MAX){
		assert(s!=t&&limit>=0);
		long long total=0;
		vector<int> level(out.size()),cur(out.size()),q,path;
		q.reserve(out.size());
		while(total<limit){
			fill(level.begin(),level.end(),-1);
			fill(cur.begin(),cur.end(),0);
			q.clear();
			q.push_back(s);
			level[s]=0;
			for(size_t i=0;i<q.size()&&level[t]<0;++i){
				int u=q[i];
				for(int id:out[u]){
					int v=a[id].to;
					if(!a[id].cap||level[v]>=0) continue;
					level[v]=level[u]+1;
					if(v==t) break;
					q.push_back(v);
				}
			}
			if(level[t]<0) break;
			int u=s;
			path.clear();
			while(total<limit){
				if(u==t){
					long long f=limit-total;
					for(int id:path) f=min(f,a[id].cap);
					int cut=path.size();
					for(int i=0;i<(int)path.size();++i){
						int id=path[i];
						push(id,f);
						if(!a[id].cap) cut=min(cut,i);
					}
					total+=f;
					if(total==limit) return total;
					// 只退回第一条饱和边的起点，其前缀还能继续增广。
					u=a[path[cut]^1].to;
					++cur[u];
					path.resize(cut);
					continue;
				}
				int &i=cur[u];
				while(i<(int)out[u].size()){
					int id=out[u][i];
					if(a[id].cap&&level[a[id].to]==level[u]+1) break;
					++i;
				}
				if(i==(int)out[u].size()){
					level[u]=-1;
					if(u==s) break;
					u=a[path.back()^1].to;
					++cur[u];
					path.pop_back();
				} else{
					int id=out[u][i];
					path.push_back(id);
					u=a[id].to;
				}
			}
		}
		return total;
	}

	// h 使所有残量边的约化费用非负。每次增广 O((V+E) log V)。
	vector<pair<long long,FlowCost>> slope(int s,int t,long long limit,vector<FlowCost> &h,FlowCost initial=0){
		const FlowCost big=FlowCost(1)<<120;
		vector<pair<long long,FlowCost>> curve{{0,initial}};
		FlowCost last_marginal=-big;
		vector<FlowCost> dist(out.size());
		vector<int> prev_edge(out.size()),same;
		using Item=pair<FlowCost,int>;
		vector<Item> heap;
		greater<Item> cmp;
		while(curve.back().first<limit){
			fill(dist.begin(),dist.end(),big);
			dist[s]=0;
			heap.clear();
			same.assign(1,s);
			while(!same.empty()||!heap.empty()){
				int u;
				if(!same.empty()){
					u=same.back();
					same.pop_back();
				} else{
					pop_heap(heap.begin(),heap.end(),cmp);
					auto [key,vertex]=heap.back();
					heap.pop_back();
					u=vertex;
					if(key!=dist[u]) continue;
				}
				if(u==t) break;
				for(int id:out[u])
					if(a[id].cap){
						int v=a[id].to;
						FlowCost candidate=dist[u]+a[id].cost+h[u]-h[v];
						if(candidate>=dist[v]) continue;
						dist[v]=candidate;
						prev_edge[v]=id;
						// 约化费用为零的弧可直接延伸当前最短路。
						if(candidate==dist[u])
							same.push_back(v);
						else{
							heap.emplace_back(candidate,v);
							push_heap(heap.begin(),heap.end(),cmp);
						}
					}
			}
			if(dist[t]==big) break;
			for(size_t i=0;i<h.size();++i) h[i]+=min(dist[i],dist[t]);
			auto [value,cost]=curve.back();
			long long f=limit-value;
			for(int v=t;v!=s;v=a[prev_edge[v]^1].to) f=min(f,a[prev_edge[v]].cap);
			for(int v=t;v!=s;v=a[prev_edge[v]^1].to) push(prev_edge[v],f);
			FlowCost marginal=h[t]-h[s];
			if(marginal==last_marginal) curve.pop_back();
			curve.push_back({value+f,cost+f*marginal});
			last_marginal=marginal;
		}
		return curve;
	}
};

template<bool Directed>
auto GraphCore<Directed>::capacity_network() const -> Residual{
	Residual r(n);
	r.a.reserve(edges.size()*(Directed?2:4));
	for(int u=0;u<n;++u) r.out[u].reserve(Directed?size_t(deg(u)):2*adj[u].size());
	for(auto e:edges){
		r.add(e.u,e.v,e.w);
		if constexpr(!Directed) r.add(e.v,e.u,e.w);
	}
	return r;
}

template<bool Directed>
struct GraphCore<Directed>::BoundedFlow{
	long long value;
	FlowCost cost;
	vector<long long> flow;
};

// 负费用边先取上界。超源汇补足结点供需时，初始残量费用非负。
// sign=1/-1 求非负 s-t 流的最大/最小值，0 求可行环流。
template<bool Directed>
auto GraphCore<Directed>::solve_bounds(const vector<long long> &lower,const vector<long long> &cost,int s,int t,
    int sign) const -> optional<BoundedFlow>{
	static_assert(Directed,"bounds require a directed graph");
	assert(edges.size()==lower.size()&&(cost.empty()||edges.size()==cost.size()));
	if(sign) check_flow_st(s,t);
	Residual r(n+2);
	r.a.reserve(2*edges.size());
	for(int u=0;u<n;++u) r.out[u].reserve(size_t(deg(u))+1);
	vector<long long> balance(n);
	FlowCost basecost=0;
	for(int i=0;i<(int)edges.size();++i){
		auto e=edges[i];
		long long lo=lower[i],c=cost.empty()?0:cost[i];
		assert(0<=lo&&lo<=e.w);
		int id=r.add(e.u,e.v,e.w-lo,c);
		long long f=lo;
		if(c<0) r.push(id,e.w-lo),f=e.w;
		balance[e.u]-=f;
		balance[e.v]+=f;
		basecost+=FlowCost(f)*c;
	}
	int return_edge=sign?r.add(t,s,LLONG_MAX):-1;
	long long demand=0;
	for(int v=0;v<n;++v){
		if(balance[v]>0) r.add(n,v,balance[v]),demand+=balance[v];
		if(balance[v]<0) r.add(v,n+1,-balance[v]);
	}
	if(cost.empty()){
		if(r.dinic(n,n+1,demand)!=demand) return nullopt;
	} else{
		vector<FlowCost> h(n+2);
		auto res=r.slope(n,n+1,demand,h,basecost).back();
		if(res.first!=demand) return nullopt;
		basecost=res.second;
	}
	long long f=0;
	if(sign){
		// 超源、超汇与 t→s 的辅助边已经完成平衡，删去它们后只在原图上增广。
		f=r.a[return_edge^1].cap;
		for(int id=return_edge;id<(int)r.a.size();++id) r.a[id].cap=0;
		f+=sign>0?r.dinic(s,t,LLONG_MAX-f):-r.dinic(t,s,f);
	}
	vector<long long> edge_flow=lower;
	for(int i=0;i<(int)edge_flow.size();++i) edge_flow[i]+=r.a[2*i+1].cap;
	return BoundedFlow{f,basecost,std::move(edge_flow)};
}

template<bool Directed>
auto GraphCore<Directed>::bounded_feasible_flow(const vector<long long> &lower) const -> optional<BoundedFlow>{
	return solve_bounds(lower,{},-1,-1,0);
}

template<bool Directed>
auto GraphCore<Directed>::bounded_max_flow(int s,int t,const vector<long long> &lower) const -> optional<BoundedFlow>{
	return solve_bounds(lower,{},s,t,1);
}

template<bool Directed>
auto GraphCore<Directed>::bounded_min_flow(int s,int t,const vector<long long> &lower) const -> optional<BoundedFlow>{
	return solve_bounds(lower,{},s,t,-1);
}

template<bool Directed>
auto GraphCore<Directed>::bounded_mcmf(const vector<long long> &lower,const vector<long long> &cost) const
    -> optional<BoundedFlow>{
	return solve_bounds(lower,cost,-1,-1,0);
}

// 允许负费用环。曲线从 (0, 最小费用环流的费用) 起；同一边际费用合并一段。
template<bool Directed>
auto GraphCore<Directed>::min_cost_slope(int s,int t,const vector<long long> &cost,long long limit) const
    -> vector<pair<long long,FlowCost>>{
	static_assert(Directed,"cost flow requires a directed graph");
	check_flow_st(s,t);
	assert(edges.size()==cost.size()&&limit>=0);
	// 先优化流量为 0 的环流，再在其残量网络上用势能增广。
	// 非负费用时零流已经最优，可以直接从空残量流开始。
	if(none_of(cost.begin(),cost.end(),[](long long c){return c<0;})){
		Residual network(n);
		network.a.reserve(2*edges.size());
		for(int u=0;u<n;++u) network.out[u].reserve(deg(u));
		for(int i=0;i<(int)edges.size();++i){
			auto e=edges[i];
			network.add(e.u,e.v,e.w,cost[i]);
		}
		vector<FlowCost> potential(n);
		return network.slope(s,t,limit,potential);
	}
	auto initial=bounded_mcmf(vector<long long>(edges.size()),cost).value();
	Residual r(n);
	r.a.reserve(2*edges.size());
	for(int u=0;u<n;++u) r.out[u].reserve(deg(u));
	for(int i=0;i<(int)edges.size();++i){
		auto e=edges[i];
		int id=r.add(e.u,e.v,e.w,cost[i]);
		r.push(id,initial.flow[i]);
	}
	vector<FlowCost> h(n);
	for(int k=1;k<n;++k){
		bool changed=false;
		for(int u=0;u<n;++u)
			for(int id:r.out[u]){
				auto e=r.a[id];
				if(e.cap&&h[e.to]>h[u]+e.cost) h[e.to]=h[u]+e.cost,changed=true;
			}
		if(!changed) break;
	}
	return r.slope(s,t,limit,h,initial.cost);
}

template<bool Directed>
auto GraphCore<Directed>::min_cost_max_flow(int s,int t,const vector<long long> &cost,long long limit) const
    -> pair<long long,FlowCost>{
	return min_cost_slope(s,t,cost,limit).back();
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::bounded_max_flow(int s,int t,const vector<long long> &lower) const{
	return Core::bounded_max_flow(s-Base,t-Base,lower);
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::bounded_min_flow(int s,int t,const vector<long long> &lower) const{
	return Core::bounded_min_flow(s-Base,t-Base,lower);
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::min_cost_slope(int s,int t,const vector<long long> &cost,long long limit) const{
	return Core::min_cost_slope(s-Base,t-Base,cost,limit);
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::min_cost_max_flow(int s,int t,const vector<long long> &cost,long long limit) const{
	return Core::min_cost_max_flow(s-Base,t-Base,cost,limit);
}

#endif
