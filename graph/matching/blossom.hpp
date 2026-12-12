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

#ifndef OTOMACHI_GRAPH_MATCHING_BLOSSOM_HPP
#define OTOMACHI_GRAPH_MATCHING_BLOSSOM_HPP

// 一般图最大匹配与带权匹配。
// Edmonds 带花树，同库 graph/matching/general.cpp 的缩花与增广。O(nm+n^3)。
template<bool Directed>
auto GraphCore<Directed>::general_matching() const -> vector<int>{
	static_assert(!Directed,"matching requires an undirected graph");
	vector<int> mate(n,-1),pre(n),base(n);
	// 先贪心取得一个极大匹配，仅对剩余的点搜索增广路。
	for(int u=0;u<n;++u)
		if(mate[u]<0)
			for(auto e:adj[u])
				if(u!=e.to&&mate[e.to]<0){
					mate[u]=e.to;
					mate[e.to]=u;
					break;
				}
	vector<char> seen(n),ancestor(n),blossom(n);
	vector<int> q;
	q.reserve(n);
	for(int root=0;root<n;++root)
		if(mate[root]==-1&&!adj[root].empty()){
			iota(base.begin(),base.end(),0);
			fill(pre.begin(),pre.end(),-1);
			fill(seen.begin(),seen.end(),false);
			q.assign(1,root);
			seen[root]=true;
			bool found=false;
			for(size_t i=0;i<q.size()&&!found;++i){
				int u=q[i];
				for(auto a:adj[u]){
					int v=a.to;
					if(base[u]==base[v]||mate[u]==v) continue;
					if(v==root||(mate[v]>=0&&pre[mate[v]]>=0)){
						fill(ancestor.begin(),ancestor.end(),false);
						fill(blossom.begin(),blossom.end(),false);
						int p=base[u];
						for(;;){
							ancestor[p]=true;
							if(mate[p]<0) break;
							p=base[pre[mate[p]]];
						}
						p=base[v];
						while(!ancestor[p]) p=base[pre[mate[p]]];
						auto mark=[&](int x,int via){
							while(base[x]!=p){
								blossom[base[x]]=blossom[base[mate[x]]]=true;
								pre[x]=via;
								via=mate[x];
								x=pre[via];
							}
						};
						mark(u,v);
						mark(v,u);
						for(int x=0;x<n;++x)
							if(blossom[base[x]]){
								base[x]=p;
								if(!seen[x]) seen[x]=true,q.push_back(x);
							}
					} else if(pre[v]<0){
						pre[v]=u;
						if(mate[v]<0){
							while(v>=0){
								int x=pre[v],next=mate[x];
								mate[x]=v;
								mate[v]=x;
								v=next;
							}
							found=true;
							break;
						}
						if(!seen[mate[v]]) seen[mate[v]]=true,q.push_back(mate[v]);
					}
				}
			}
		}
	return mate;
}

// 带权 Edmonds 带花树：求总权最大匹配，可留空点。内部用 1..n 及花编号。
// 重边只取较大者，自环和非正权边均可忽略。O(n^3) 时间，O(n^2) 空间。
template<bool Directed>
struct GraphCore<Directed>::WeightedBlossom{
	struct Link{
		int u=0,v=0;
		long long w=0;
	};

	int n,used,size;
	vector<vector<Link>> g;
	vector<vector<int>> flower,from;
	vector<FlowCost> label;
	// base 是当前最外层的花。state=-1/0/1 分别代表未访问、外点、内点。
	// slack[x] 是从外点连向 x 且对偶松弛量最小的边的起点。
	vector<int> mate,slack,base,parent,state,seen;
	int stamp=0;
	queue<int> q;

	explicit WeightedBlossom(int n)
	    :n(n),used(n),size(2*n+1),g(size,vector<Link>(size)),flower(size),from(size,vector<int>(n+1)),
	      label(size),mate(size),slack(size),base(size),parent(size),state(size),seen(size){
		for(int u=1;u<=n;++u) base[u]=from[u][u]=u;
	}

	void add(int u,int v,long long w){
		if(u!=v&&w>g[u][v].w) g[u][v]={u,v,w},g[v][u]={v,u,w};
	}

	FlowCost gap(Link e) const{return label[e.u]+label[e.v]-2*FlowCost(e.w);}

	void improve(int u,int x){
		if(!slack[x]||gap(g[u][x])<gap(g[slack[x]][x])) slack[x]=u;
	}

	void reset_slack(int x){
		slack[x]=0;
		for(int u=1;u<=n;++u)
			if(g[u][x].w&&base[u]!=x&&state[base[u]]==0) improve(u,x);
	}

	void enqueue(int x){
		if(x<=n)
			q.push(x);
		else
			for(int y:flower[x]) enqueue(y);
	}

	void set_base(int x,int b){
		base[x]=b;
		if(x>n)
			for(int y:flower[x]) set_base(y,b);
	}

	// 调整花的方向，使偶数段 0..p 构成交错路。
	int orient(int b,int x){
		auto &f=flower[b];
		int p=int(find(f.begin(),f.end(),x)-f.begin());
		if(p&1){
			std::reverse(f.begin()+1,f.end());
			p=(int)f.size()-p;
		}
		return p;
	}

	void link(int u,int v){
		Link e=g[u][v];
		mate[u]=e.v;
		if(u<=n) return;
		int x=from[u][e.u],p=orient(u,x);
		for(int i=0;i<p;++i) link(flower[u][i],flower[u][i^1]);
		link(x,v);
		rotate(flower[u].begin(),flower[u].begin()+p,flower[u].end());
	}

	void augment(int u,int v){
		while(u){
			int x=base[mate[u]];
			link(u,v);
			if(!x) break;
			v=x;
			u=base[parent[x]];
			link(x,u);
		}
	}

	int common(int u,int v){
		++stamp;
		while(u||v){
			if(u){
				if(seen[u]==stamp) return u;
				seen[u]=stamp;
				u=base[mate[u]];
				if(u) u=base[parent[u]];
			}
			swap(u,v);
		}
		return 0;
	}

	// 两个同树外点相连，沿交错路回溯到公共祖先 p。将所得奇环收缩为新外点。
	void contract(int u,int p,int v){
		int b=n+1;
		while(b<=used&&base[b]) ++b;
		used=max(used,b);
		label[b]=0;
		state[b]=0;
		mate[b]=mate[p];
		auto &f=flower[b];
		f={p};
		auto collect=[&](int x){
			while(x!=p){
				f.push_back(x);
				int y=base[mate[x]];
				f.push_back(y);
				enqueue(y);
				x=base[parent[y]];
			}
		};
		collect(u);
		std::reverse(f.begin()+1,f.end());
		collect(v);
		set_base(b,b);
		for(int x=1;x<=used;++x) g[b][x]=g[x][b]={};
		fill(from[b].begin(),from[b].end(),0);
		for(int y:f){
			for(int x=1;x<=used;++x)
				if(g[y][x].w&&(!g[b][x].w||gap(g[y][x])<gap(g[b][x]))){
					g[b][x]=g[y][x];
					g[x][b]=g[x][y];
				}
			for(int x=1;x<=n;++x)
				if(from[y][x]) from[b][x]=y;
		}
		reset_slack(b);
	}

	// 内花的对偶变量降至零，恢复入边到花基之间的交错路。
	void expand(int b){
		auto &f=flower[b];
		for(int x:f) set_base(x,x);
		int x=from[b][g[b][parent[b]].u],p=orient(b,x);
		for(int i=0;i<p;i+=2){
			int a=f[i],c=f[i+1];
			parent[a]=g[c][a].u;
			state[a]=1;
			state[c]=0;
			slack[a]=0;
			reset_slack(c);
			enqueue(c);
		}
		state[x]=1;
		parent[x]=parent[b];
		for(int i=p+1;i<(int)f.size();++i) state[f[i]]=-1,reset_slack(f[i]);
		base[b]=0;
	}

	bool tight(Link e){
		int u=base[e.u],v=base[e.v];
		if(state[v]==-1){
			parent[v]=e.u;
			state[v]=1;
			int x=base[mate[v]];
			slack[v]=slack[x]=0;
			state[x]=0;
			enqueue(x);
		} else if(state[v]==0){
			int p=common(u,v);
			if(!p){
				augment(u,v);
				augment(v,u);
				return true;
			}
			contract(u,p,v);
		}
		return false;
	}

	// 一个阶段只增广一次。没有新的紧边时，同步调整所有外点、内点与花的对偶变量。
	bool phase(){
		fill(state.begin(),state.end(),-1);
		fill(slack.begin(),slack.end(),0);
		q={};
		for(int x=1;x<=used;++x)
			if(base[x]==x&&!mate[x]) parent[x]=0,state[x]=0,enqueue(x);
		if(q.empty()) return false;
		for(;;){
			while(!q.empty()){
				int u=q.front();
				q.pop();
				if(state[base[u]]==1) continue;
				for(int v=1;v<=n;++v)
					if(g[u][v].w&&base[u]!=base[v]){
						if(!gap(g[u][v])){
							if(tight(g[u][v])) return true;
						} else
							improve(u,base[v]);
					}
			}
			FlowCost d=FlowCost(1)<<120;
			for(int b=n+1;b<=used;++b)
				if(base[b]==b&&state[b]==1) d=min(d,label[b]/2);
			for(int x=1;x<=used;++x)
				if(base[x]==x&&slack[x]){
					FlowCost z=gap(g[slack[x]][x]);
					if(state[x]==-1) d=min(d,z);
					if(state[x]==0) d=min(d,z/2);
				}
			for(int u=1;u<=n;++u){
				if(state[base[u]]==0){
					if(label[u]<=d) return false;
					label[u]-=d;
				} else if(state[base[u]]==1)
					label[u]+=d;
			}
			for(int b=n+1;b<=used;++b)
				if(base[b]==b){
					if(state[b]==0) label[b]+=2*d;
					if(state[b]==1) label[b]-=2*d;
				}
			for(int x=1;x<=used;++x)
				if(base[x]==x&&slack[x]&&base[slack[x]]!=x&&!gap(g[slack[x]][x])&&tight(g[slack[x]][x]))
					return true;
			for(int b=n+1;b<=used;++b)
				if(base[b]==b&&state[b]==1&&!label[b]) expand(b);
		}
	}

	pair<FlowCost,vector<int>> solve(){
		long long mx=0;
		for(int u=1;u<=n;++u)
			for(int v=1;v<=n;++v) mx=max(mx,g[u][v].w);
		fill(label.begin()+1,label.begin()+n+1,mx);
		while(phase()){}
		FlowCost total=0;
		vector<int> ans(n,-1);
		for(int u=1;u<=n;++u)
			if(mate[u]){
				ans[u-1]=mate[u]-1;
				if(mate[u]<u) total+=g[u][mate[u]].w;
			}
		return {total,move(ans)};
	}
};

template<bool Directed>
auto GraphCore<Directed>::general_weighted_matching() const -> pair<FlowCost,vector<int>>{
	static_assert(!Directed,"matching requires an undirected graph");
	WeightedBlossom b(n);
	for(auto e:edges) b.add(e.u+1,e.v+1,e.w);
	return b.solve();
}

template<bool Directed,int Base>
auto Graph<Directed,Base>::general_weighted_matching() const{
	auto r=Core::general_weighted_matching();
	shift(r.second);
	pad(r.second);
	return r;
}

#endif
