// 已内嵌 graph/connectivity/bipartite.hpp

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

#ifndef OTOMACHI_GRAPH_TRANSFORM_HPP
#define OTOMACHI_GRAPH_TRANSFORM_HPP

// 矩阵、网格读入和图的变换。无向图的邻接矩阵须对称。
// 无向矩阵应对称，只取上三角（含对角线），no_edge 表示无边。
template<bool Directed>
auto GraphCore<Directed>::read_matrix(Weight no_edge,istream &in) -> void{
	for(int u=0;u<n;++u)
		for(int v=0;v<n;++v){
			Weight w;
			in>>w;
			if(w!=no_edge&&(Directed||u<=v)) add_edge(u,v,w);
		}
}

// 重建为 h*w 个点。读 h 行字符，(r,c) 的外部编号为 r*w+c+Base，墙保留为孤点。
template<bool Directed>
auto GraphCore<Directed>::read_grid(int h,int w,int dirs,char wall,istream &in) -> void{
	assert(h>=0&&w>0&&1LL*h*w<=INT_MAX&&(dirs==4||dirs==8));
	vector<string> grid(h);
	for(auto &row:grid){
		in>>row;
		assert((int)row.size()==w);
	}
	resize(h*w);
	const int dr[]={-1,0,1,0,-1,-1,1,1},dc[]={0,1,0,-1,-1,1,-1,1};
	for(int r=0;r<h;++r)
		for(int c=0;c<w;++c)
			if(grid[r][c]!=wall){
				for(int k=0;k<dirs;++k){
					int a=r+dr[k],b=c+dc[k],u=r*w+c;
					if(a<0||a>=h||b<0||b>=w||grid[a][b]==wall) continue;
					if(Directed||u<a*w+b) add_edge(u,a*w+b);
				}
			}
}

template<bool Directed>
auto GraphCore<Directed>::reverse() const -> GraphCore{
	GraphCore g(n);
	g.reserve_edges(edges.size());
	for(int u=0;u<n;++u) g.adj[u].reserve(in_deg(u));
	for(auto e:edges) g.add_edge(e.v,e.u,e.w);
	return g;
}

template<bool Directed>
auto GraphCore<Directed>::to_undirected() const -> GraphCore<false>{
	GraphCore<false> g(n);
	g.reserve_edges(edges.size());
	for(int u=0;u<n;++u) g.adj[u].reserve(deg(u));
	for(auto e:edges) g.add_edge(e.u,e.v,e.w);
	return g;
}

// 按简单图取补，无自环，边权为 1。O(n^2+m)。
template<bool Directed>
auto GraphCore<Directed>::complement() const -> GraphCore{
	GraphCore g(n);
	vector<int> seen(n,-1);
	for(int u=0;u<n;++u){
		for(auto a:adj[u]) seen[a.to]=u;
		for(int v=Directed?0:u+1;v<n;++v)
			if(u!=v&&seen[v]!=u) g.add_edge(u,v);
	}
	return g;
}

#endif

#ifndef OTOMACHI_GRAPH_CONNECTIVITY_BIPARTITE_HPP
#define OTOMACHI_GRAPH_CONNECTIVITY_BIPARTITE_HPP

// 二分图判定、染色与奇环。
// 二分染色与奇环按无向邻接关系计算。返回 {颜色, 空} 或 {空, 奇环}。
template<bool Directed>
auto GraphCore<Directed>::bipartition() const -> pair<vector<int>,vector<int>>{
	if constexpr(Directed) return to_undirected().bipartition();
	vector<int> color(n,-1),parent(n,-1),q;
	q.reserve(n);
	for(int r=0;r<n;++r)
		if(color[r]<0){
			color[r]=0;
			q.assign(1,r);
			for(size_t i=0;i<q.size();++i){
				int u=q[i];
				for(auto a:adj[u]){
					int v=a.to;
					if(color[v]<0){
						color[v]=color[u]^1;
						parent[v]=u;
						q.push_back(v);
					} else if(color[u]==color[v]){
						// BFS 边的两端最多相差一层，同色时两端必在同一层。
						vector<int> left{u},right{v};
						while(left.back()!=right.back()){
							left.push_back(parent[left.back()]);
							right.push_back(parent[right.back()]);
						}
						right.pop_back();
						left.insert(left.end(),right.rbegin(),right.rend());
						left.push_back(u);
						return {{},left};
					}
				}
			}
		}
	return {move(color),vector<int>{}};
}

template<bool Directed>
auto GraphCore<Directed>::get_bipartite_color() const -> vector<int>{
	return bipartition().first;
}

template<bool Directed>
auto GraphCore<Directed>::is_bipartite() const -> bool{
	return bipartition().second.empty();
}

template<bool Directed>
auto GraphCore<Directed>::find_odd_cycle() const -> vector<int>{
	return bipartition().second;
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::bipartition() const{
	auto p=Core::bipartition();
	pad(p.first);
	shift(p.second);
	return p;
}

#endif

#ifndef OTOMACHI_GRAPH_MATCHING_BIPARTITE_HPP
#define OTOMACHI_GRAPH_MATCHING_BIPARTITE_HPP

// 二分图匹配、最小点覆盖、最大独立集与带权完美匹配。
// 匹配返回 mate，未匹配点为 -1。二分图接口在输入含奇环时抛出 invalid_argument。
// color 由每个连通块的任意一个点开始二染色。
template<bool Directed>
auto GraphCore<Directed>::matching_colors() const -> vector<int>{
	static_assert(!Directed,"matching requires an undirected graph");
	auto color=get_bipartite_color();
	if(n&&color.empty()) throw invalid_argument("graph is not bipartite");
	return color;
}

// Hopcroft-Karp，O((n+m)sqrt(n))。只把左部点压入显式栈。
template<bool Directed>
auto GraphCore<Directed>::bipartite_matching() const -> vector<int>{
	return match_by_color(matching_colors());
}

// BFS 只给左部点分层。栈内相邻两点由一条非匹配边和一条匹配边相连。
// 沿最短增广路回退时，旧匹配点就是上一层要接入的右部点。
template<bool Directed>
auto GraphCore<Directed>::match_by_color(const vector<int> &color) const -> vector<int>{
	vector<int> mate(n,-1),level(n),cur(n),q,path;
	q.reserve(n);
	for(int u=0;u<n;++u)
		if(!color[u]){
			for(auto e:adj[u])
				if(mate[e.to]<0){
					mate[u]=e.to;
					mate[e.to]=u;
					break;
				}
		}
	for(;;){
		fill(level.begin(),level.end(),-1);
		fill(cur.begin(),cur.end(),0);
		q.clear();
		for(int u=0;u<n;++u)
			if(!color[u]&&mate[u]<0){
				level[u]=0;
				q.push_back(u);
			}
		size_t roots=q.size();
		int shortest=INT_MAX;
		for(size_t i=0;i<q.size();++i){
			int u=q[i];
			if(level[u]>=shortest) break;
			for(auto e:adj[u]){
				int w=mate[e.to];
				if(w<0)
					shortest=level[u]+1;
				else if(level[w]<0){
					level[w]=level[u]+1;
					q.push_back(w);
				}
			}
		}
		if(shortest==INT_MAX) return mate;
		for(size_t i=0;i<roots;++i){
			int root=q[i];
			path.push_back(root);
			while(!path.empty()){
				int u=path.back();
				if(cur[u]==(int)adj[u].size()){
					level[u]=-1;
					path.pop_back();
					continue;
				}
				int v=adj[u][cur[u]++].to,w=mate[v];
				if(w>=0){
					if(level[w]==level[u]+1&&level[w]<shortest) path.push_back(w);
				} else if(level[u]+1==shortest){
					while(!path.empty()){
						int x=path.back();
						path.pop_back();
						int old=mate[x];
						mate[x]=v;
						mate[v]=x;
						level[x]=-1;
						v=old;
					}
				}
			}
		}
	}
}

// 最小点覆盖与最大独立集均返回点编号列表。
template<bool Directed>
auto GraphCore<Directed>::bipartite_min_vertex_cover() const -> vector<int>{
	auto color=matching_colors(),mate=match_by_color(color);
	vector<int> q,cover;
	q.reserve(n);
	vector<char> seen(n);
	for(int u=0;u<n;++u)
		if(!color[u]&&mate[u]<0) seen[u]=true,q.push_back(u);
	for(size_t i=0;i<q.size();++i){
		int u=q[i];
		for(auto a:adj[u]){
			int v=a.to;
			if((mate[u]==v)!=bool(color[u])||seen[v]) continue;
			seen[v]=true;
			q.push_back(v);
		}
	}
	for(int u=0;u<n;++u)
		if(bool(color[u])==bool(seen[u])) cover.push_back(u);
	return cover;
}

template<bool Directed>
auto GraphCore<Directed>::bipartite_max_independent_set() const -> vector<int>{
	vector<char> used(n);
	vector<int> ans;
	for(int u:bipartite_min_vertex_cover()) used[u]=true;
	for(int u=0;u<n;++u)
		if(!used[u]) ans.push_back(u);
	return ans;
}

// KM / Hungarian；缺边和负权均可，无完美匹配返回 nullopt。O(n^3)。
template<bool Directed>
auto GraphCore<Directed>::km_matching() const -> optional<pair<FlowCost,vector<int>>>{
	auto color=matching_colors();
	vector<int> left,right;
	for(int u=0;u<n;++u) (color[u]?right:left).push_back(u);
	if(left.size()!=right.size()) return nullopt;
	const FlowCost big=FlowCost(1)<<120;
	int k=(int)left.size();
	vector<int> pos(n);
	for(int i=1;i<=k;++i) pos[right[i-1]]=i;
	vector<vector<FlowCost>> a(k+1,vector<FlowCost>(k+1,big));
	for(int i=1;i<=k;++i)
		for(auto e:adj[left[i-1]]) a[i][pos[e.to]]=min(a[i][pos[e.to]],-FlowCost(e.w));
	vector<FlowCost> u(k+1),v(k+1);
	vector<int> p(k+1),way(k+1);
	vector<FlowCost> slack(k+1);
	vector<char> used(k+1);
	for(int i=1;i<=k;++i){
		fill(slack.begin(),slack.end(),big);
		fill(used.begin(),used.end(),false);
		int col=0;
		p[0]=i;
		do{
			int row=p[col],next=-1;
			FlowCost delta=big;
			used[col]=true;
			for(int j=1;j<=k;++j)
				if(!used[j]){
					if(a[row][j]!=big){
						FlowCost reduced=a[row][j]-u[row]-v[j];
						if(reduced<slack[j]) slack[j]=reduced,way[j]=col;
					}
					if(slack[j]<delta) delta=slack[j],next=j;
				}
			if(next==-1) return nullopt;
			for(int j=0;j<=k;++j){
				if(used[j])
					u[p[j]]+=delta,v[j]-=delta;
				else if(slack[j]!=big)
					slack[j]-=delta;
			}
			col=next;
		} while(p[col]);
		do{
			int last=way[col];
			p[col]=p[last];
			col=last;
		} while(col);
	}
	vector<int> mate(n,-1);
	FlowCost weight=0;
	for(int j=1;j<=k;++j){
		int x=left[p[j]-1],y=right[j-1];
		mate[x]=y;
		mate[y]=x;
		weight-=a[p[j]][j];
	}
	return pair<FlowCost,vector<int>>{weight,move(mate)};
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::km_matching() const{
	auto r=Core::km_matching();
	if(r){
		shift(r->second);
		pad(r->second);
	}
	return r;
}

#endif
