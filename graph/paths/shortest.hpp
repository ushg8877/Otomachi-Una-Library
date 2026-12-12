// 已内嵌 graph/paths/dijkstra.hpp graph/topo.hpp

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

#ifndef OTOMACHI_GRAPH_PATHS_DIJKSTRA_HPP
#define OTOMACHI_GRAPH_PATHS_DIJKSTRA_HPP

// 非负边权最短路。g.dijkstra(s) 只求距离，g.dijkstra_paths(s) 同时记录前驱。
template<bool Directed>
auto GraphCore<Directed>::zero_one_bfs(int s) const -> vector<Weight>{
	vector<Weight> d(n,INF);
	deque<pair<int,int>> q;
	d.at(s)=0;
	q.emplace_back(0,s);
	while(!q.empty()){
		auto [du,u]=q.front();
		q.pop_front();
		if(du!=d[u]) continue;
		for(auto [v,id,w]:adj[u]){
			assert(w==0||w==1);
			if(du+w>=d[v]) continue;
			d[v]=du+w;
			if(w)
				q.emplace_back(d[v],v);
			else
				q.emplace_front(d[v],v);
		}
	}
	return d;
}

template<bool Directed>
struct GraphCore<Directed>::Paths{
	vector<Weight> dist;
	vector<int> parent;
	bool negative_cycle;

	// 单次搜索后可多次还原路径，O(路径长度)。
	vector<int> path_to(int t) const{
		if(dist.at(t)==INF||dist[t]==NEG_INF) return {};
		vector<int> path;
		for(int u=t;u!=-1;u=parent[u]) path.push_back(u);
		std::reverse(path.begin(),path.end());
		return path;
	}
};

// 单调非负整数键，按与上次取出值最高的不同位分桶。
// 只要 0 号桶非空即可直接取最小值，否则仅重分第一个非空桶。
template<bool Directed>
struct GraphCore<Directed>::DistanceQueue{
	using Item=pair<ll,int>;
	array<vector<Item>,64> bucket;
	unsigned long long mask=0;
	ll last=0;

	bool empty() const{return mask==0;}

	void emplace(ll d,int u){
		unsigned long long x=d^last;
		int i=x?64-__builtin_clzll(x):0;
		mask|=1ULL<<i;
		bucket[i].emplace_back(d,u);
	}

	Item pop(){
		if(!(mask&1)){
			int i=__builtin_ctzll(mask);
			auto &b=bucket[i];
			last=b.front().first;
			for(auto [d,u]:b) last=min(last,d);
			mask^=1ULL<<i;
			for(auto [d,u]:b) emplace(d,u);
			b.clear();
		}
		Item item=bucket[0].back();
		bucket[0].pop_back();
		if(bucket[0].empty()) mask^=1;
		return item;
	}
};

template<bool Directed>
template<bool Record>
auto GraphCore<Directed>::run_dijkstra(int s,int skip) const -> Paths{
	vector<Weight> dist(n,INF);
	vector<int> parent(Record?n:0,-1);
	DistanceQueue heap;
	dist.at(s)=0;
	heap.emplace(0,s);
	while(!heap.empty()){
		auto [du,u]=heap.pop();
		if(du!=dist[u]) continue;
		for(auto [v,id,w]:adj[u]){
			if(id==skip) continue;
			assert(w>=0);
			if(w>=dist[v]-du) continue;
			dist[v]=du+w;
			if constexpr(Record) parent[v]=u;
			heap.emplace(dist[v],v);
		}
	}
	return {move(dist),move(parent),false};
}

// 非负边权，64 位基数堆。每个入堆元素最多重分 63 次，等距时保留先发现的路径。
// skip 屏蔽一条原边。auto result=g.dijkstra_paths(s); auto vertices=result.path_to(t);
template<bool Directed>
auto GraphCore<Directed>::dijkstra_paths(int s,int skip) const -> Paths{
	return run_dijkstra<true>(s,skip);
}

template<bool Directed>
auto GraphCore<Directed>::dijkstra(int s) const -> vector<Weight>{
	return run_dijkstra<false>(s).dist;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::dijkstra_paths(int s,int skip) const{
	auto p=Core::dijkstra_paths(s-Base,raw(skip));
	shift(p.parent);
	pad(p.parent);
	pad(p.dist);
	return p;
}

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

#ifndef OTOMACHI_GRAPH_PATHS_SHORTEST_HPP
#define OTOMACHI_GRAPH_PATHS_SHORTEST_HPP

// 带负边的最短路、差分约束、全源最短路、最小环与前 k 短路。
template<bool Directed>
auto GraphCore<Directed>::pack_paths(const vector<__int128> &dist,vector<int> parent,const vector<char> &unbounded) const
    -> Paths{
	vector<Weight> result(n);
	bool has_negative_cycle=false;
	for(int i=0;i<n;++i){
		if(unbounded[i]){
			has_negative_cycle=true;
			result[i]=NEG_INF;
			parent[i]=-1;
		} else
			result[i]=dist[i]==BIG?INF:finite(dist[i]);
	}
	return {move(result),move(parent),has_negative_cycle};
}

// O(nm)。第 n 轮仍可松弛的点与它们能到达的点，距离均为负无穷。
template<bool Directed>
auto GraphCore<Directed>::bellman_ford(int s) const -> Paths{
	vector<__int128> dist(n,BIG);
	vector<int> parent(n,-1),seeds;
	dist.at(s)=0;
	for(int i=0;i<n;++i){
		bool changed=false;
		for(int u=0;u<n;++u)
			if(dist[u]!=BIG)
				for(auto a:adj[u])
					if(dist[a.to]>dist[u]+a.w){
						dist[a.to]=dist[u]+a.w;
						parent[a.to]=u;
						changed=true;
						if(i==n-1) seeds.push_back(a.to);
					}
		if(!changed) break;
	}
	vector<char> unbounded(n);
	if(!seeds.empty()){
		auto reach=multi_bfs(seeds);
		for(int i=0;i<n;++i) unbounded[i]=reach[i]>=0;
	}
	return pack_paths(dist,move(parent),unbounded);
}

// 见证路径长达 n 条边时，改用 Bellman-Ford 标出所有受负环影响的点。
template<bool Directed>
auto GraphCore<Directed>::spfa(int s) const -> Paths{
	vector<__int128> dist(n,BIG);
	vector<int> parent(n,-1),edge_count(n);
	queue<int> pending;
	vector<char> queued(n);
	dist.at(s)=0;
	pending.push(s);
	queued[s]=true;
	while(!pending.empty()){
		int u=pending.front();
		pending.pop();
		queued[u]=false;
		for(auto a:adj[u])
			if(dist[u]+a.w<dist[a.to]){
				int v=a.to;
				dist[v]=dist[u]+a.w;
				parent[v]=u;
				edge_count[v]=edge_count[u]+1;
				if(edge_count[v]>=n) return bellman_ford(s);
				if(!queued[v]){
					queued[v]=true;
					pending.push(v);
				}
			}
	}
	return pack_paths(dist,move(parent),vector<char>(n));
}

template<bool Directed>
auto GraphCore<Directed>::weighted_paths(int s) const -> Paths{
	for(auto e:edges)
		if(e.w<0) return bellman_ford(s);
	return dijkstra_paths(s);
}

// 返回 s..t 的点序列，不可达或距离为负无穷时为空。
template<bool Directed>
auto GraphCore<Directed>::get_path(int s,int t) const -> vector<int>{
	return weighted_paths(s).path_to(t);
}

// 全源最短路 O(n^3)。负环影响到的点对标为 NEG_INF。
template<bool Directed>
auto GraphCore<Directed>::floyd() const -> vector<vector<Weight>>{
	// 非负权且简单路径权和不会溢出时，用无符号加法容纳两个 INF 之和。
	// 其余情形仍保留宽整数，区分负环、不可达和超出表示范围的有限路径。
	Weight bound=(INF-1)/max(1,n-1);
	if(all_of(edges.begin(),edges.end(),[bound](const Edge &e){return 0<=e.w&&e.w<=bound;})){
		vector<vector<Weight>> d(n,vector<Weight>(n,INF));
		for(int u=0;u<n;++u){
			d[u][u]=0;
			for(auto a:adj[u]) d[u][a.to]=min(d[u][a.to],a.w);
		}
		for(int k=0;k<n;++k){
			const auto &from=d[k];
			for(auto &row:d){
				unsigned long long via=row[k];
				if(via==INF||&row==&from) continue;
				for(int j=0;j<n;++j) row[j]=min<unsigned long long>(row[j],via+from[j]);
			}
		}
		return d;
	}
	vector<vector<__int128>> d(n,vector<__int128>(n,BIG));
	for(int u=0;u<n;++u){
		d[u][u]=0;
		for(auto a:adj[u]) d[u][a.to]=min(d[u][a.to],(__int128)a.w);
	}
	for(int k=0;k<n;++k)
		for(int i=0;i<n;++i)
			if(d[i][k]<BIG)
				for(int j=0;j<n;++j)
					if(d[k][j]<BIG) d[i][j]=max(-BIG,min(d[i][j],d[i][k]+d[k][j]));
	for(int k=0;k<n;++k)
		if(d[k][k]<0)
			for(int i=0;i<n;++i)
				if(d[i][k]<BIG)
					for(int j=0;j<n;++j)
						if(d[k][j]<BIG) d[i][j]=-BIG;
	vector<vector<Weight>> res(n,vector<Weight>(n));
	for(int i=0;i<n;++i)
		for(int j=0;j<n;++j) res[i][j]=d[i][j]==BIG?INF:d[i][j]==-BIG?NEG_INF:finite(d[i][j]);
	return res;
}

// 每条有向边表示 x[v] <= x[u]+w。返回任一组可行解，无解为 nullopt。
template<bool Directed>
auto GraphCore<Directed>::diff_constraints() const -> optional<vector<Weight>>{
	// 所有点初值为 0，等价于增加一个超级源；直接扫描原邻接表。
	vector<__int128> d(n);
	for(int i=0;i<n;++i){
		bool changed=false;
		for(int u=0;u<n;++u)
			for(auto e:adj[u]){
				if(d[e.to]<=d[u]+e.w) continue;
				d[e.to]=d[u]+e.w;
				changed=true;
			}
		if(!changed) break;
		if(i+1==n) return nullopt;
	}
	vector<Weight> h(n);
	for(int u=0;u<n;++u) h[u]=finite(d[u]);
	return h;
}

// Johnson，任意负环返回 nullopt；势能和重赋权后的有限距离也须可表示为 Weight。
template<bool Directed>
auto GraphCore<Directed>::johnson() const -> optional<vector<vector<Weight>>>{
	auto h=diff_constraints();
	if(!h) return nullopt;
	GraphCore<true> g(n);
	// 后续只读邻接表，重赋权时不再复制整张边表。
	for(int u=0;u<n;++u){
		g.adj[u].reserve(adj[u].size());
		for(auto a:adj[u]) g.adj[u].push_back({a.to,a.id,finite((__int128)a.w+(*h)[u]-(*h)[a.to])});
	}
	vector<vector<Weight>> res(n);
	for(int u=0;u<n;++u){
		res[u]=g.dijkstra(u);
		for(int v=0;v<n;++v)
			if(res[u][v]!=INF) res[u][v]=finite((__int128)res[u][v]-(*h)[u]+(*h)[v]);
	}
	return res;
}

// 取从 s 可达的全部紧边，保留原点编号。可达负环或紧边中有零权和环时返回 nullopt。
template<bool Directed>
auto GraphCore<Directed>::shortest_path_dag(int s) const -> optional<GraphCore<true>>{
	auto p=weighted_paths(s);
	if(p.negative_cycle) return nullopt;
	GraphCore<true> g(n);
	for(int u=0;u<n;++u)
		if(p.dist[u]!=INF)
			for(auto a:adj[u])
				if((__int128)p.dist[u]+a.w==p.dist[a.to]) g.add_edge(u,a.to,a.w);
	if(!g.is_dag()) return nullopt;
	return g;
}

// 非负权最小环。以环上最小编号 s 为起点，每个点只跑一次最短路。
// 有向图用回到 s 的弧闭环。无向图记录首边编号，两棵不同的最短路分支相遇时成环。
// 自环从 s 出发立即闭环，重边按编号区分。O(n(n+m)) 次基数堆操作。
template<bool Directed>
auto GraphCore<Directed>::min_cycle() const -> optional<Weight>{
	__int128 best=BIG;
	vector<Weight> dist(n);
	vector<int> first(Directed?0:n);
	for(int s=0;s<n&&best;++s){
		if(adj[s].empty()||(Directed&&!in_deg(s))) continue;
		fill(dist.begin()+s,dist.end(),INF);
		dist[s]=0;
		DistanceQueue heap;
		heap.emplace(0,s);
		while(!heap.empty()){
			auto [du,u]=heap.pop();
			if(du!=dist[u]) continue;
			if(du>=best) break;
			for(auto [v,id,w]:adj[u]){
				assert(w>=0);
				if(v<s) continue;
				if(v==s){
					if(Directed||u==s) best=min(best,(__int128)du+w);
					continue;
				}
				if constexpr(!Directed){
					int branch=u==s?id:first[u];
					if(dist[v]!=INF&&first[v]!=branch) best=min(best,(__int128)du+w+dist[v]);
					if(w>=dist[v]-du) continue;
					first[v]=branch;
				} else if(w>=dist[v]-du)
					continue;
				dist[v]=du+w;
				heap.emplace(dist[v],v);
			}
		}
	}
	if(best==BIG) return nullopt;
	return finite(best);
}

// 前 k 短游走，可重复点边，等长按条数计，s=t 含空游走。非负权，O(km) 次基数堆操作。
template<bool Directed>
auto GraphCore<Directed>::k_shortest_paths(int s,int t,int k) const -> vector<Weight>{
	assert(k>=0&&0<=s&&s<n&&0<=t&&t<n);
	DistanceQueue q;
	vector<int> pops(n);
	vector<Weight> ans;
	q.emplace(0,s);
	while(!q.empty()&&(int)ans.size()<k){
		auto [d,u]=q.pop();
		if(pops[u]==k) continue;
		++pops[u];
		if(u==t){
			ans.push_back(d);
			if((int)ans.size()==k) break;
		}
		for(auto a:adj[u])
			if(pops[a.to]<k){
				assert(a.w>=0);
				if(a.w<INF-d) q.emplace(d+a.w,a.to);
			}
	}
	return ans;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::bellman_ford(int s) const{
	auto p=Core::bellman_ford(s-Base);
	shift(p.parent);
	pad(p.parent);
	pad(p.dist);
	return p;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::spfa(int s) const{
	auto p=Core::spfa(s-Base);
	shift(p.parent);
	pad(p.parent);
	pad(p.dist);
	return p;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::weighted_paths(int s) const{
	auto p=Core::weighted_paths(s-Base);
	shift(p.parent);
	pad(p.parent);
	pad(p.dist);
	return p;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::floyd() const{
	auto d=Core::floyd();
	if constexpr(Base)
		for(auto &row:d) pad(row);
	pad(d);
	return d;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::johnson() const{
	auto d=Core::johnson();
	if constexpr(Base)
		if(d){
			for(auto &row:*d) pad(row);
			pad(*d);
		}
	return d;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::diff_constraints() const{
	auto d=Core::diff_constraints();
	if(d) pad(*d);
	return d;
}

#endif
