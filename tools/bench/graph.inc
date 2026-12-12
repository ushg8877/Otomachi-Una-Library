#if __has_include("graph/all.hpp")
#include "graph/all.hpp"
#include "tree/all.hpp"
#else
#include "graph/graph-basic.cpp"
#include "tree/tree-basic.cpp"
#endif
#include "generic/tree-dp.hpp"
#include "graph/flow/dinic.cpp"
#include "graph/matching/bipartite.cpp"
#include "graph/dijkstra.cpp"
#include "generic/shortest-path.hpp"
#ifdef OTOMACHI_GRAPH_BASIC_HPP
template<bool D=false> using BenchGraph=Graph<D,0>;
#else
template<bool D=false> using BenchGraph=Graph<D>;
#endif
mt19937 rng(12417);

int rnd(int n){return rng()%n;}

template<class F>
void bench(string label,F f){
	auto start=chrono::steady_clock::now();
	auto v=f();
	auto end=chrono::steady_clock::now();
	cout<<label<<' '<<chrono::duration<double,milli>(end-start).count()<<' '<<v<<'\n';
}

template<class V>
ull hash_vec(const V &v){
	ull s=0;
	for(auto x:v) s=s*1000003+x;
	return s;
}

int main(){
	{
		int n=75000,m=500000;
		BenchGraph<true> g(n);
		BenchGraph<> h(n);
		Dijkstra d;
		d.setRange(0,n-1);
		d.setS(0);
		for(int i=0;i<m;++i){
			int u=i<n?i:rnd(n),v=i<n?(i+1)%n:rnd(n),w=rnd(100000000);
			g.add_edge(u,v,w);
			h.add_edge(u,v,w);
			d.add_edge(u,v,w);
		}
		bench("Dijkstra",[&]{return hash_vec(g.dijkstra(0));});
		bench("DijkstraLegacy",[&]{return hash_vec(d.solve());});
		bench("DijkstraGeneric",[&]{return cp::dijkstra<cp::AdditiveDist<ll>>(g.adj,0).dist.back().value;});
		bench("SCC",[&]{return hash_vec(g.scc());});
		bench("Connected",[&]{return hash_vec(g.connected_components());});
		bench("DomTree",[&]{return hash_vec(g.build_dominator_tree(0));});
		bench("Kruskal",[&]{return h.mst_kruskal().cost;});
		bench("Prim",[&]{return h.mst_prim().cost;});
		bench("Boruvka",[&]{return h.mst_boruvka().cost;});
		bench("Triangles",[&]{return h.count_triangles();});
		bench("FourCycles",[&]{return h.count_4_cycles();});
		bench("Lowlink",[&]{return hash_vec(h.bridges());});
	}
	{
		BenchGraph<true> g(410);
		for(int i=0;i<60000;i++) g.add_edge(rnd(g.n),rnd(g.n),rnd(40000));
		bench("Floyd",[&]{
			auto f=g.floyd();
			ull s=0;
			for(auto &x:f) s+=hash_vec(x);
			return s;
		});
		BenchGraph<> h(330);
		for(int i=0;i<4800;i++) h.add_edge(rnd(h.n),rnd(h.n),rnd(200));
		bench("GlobalMinCut",[&]{return h.global_min_cut().first;});
		bench("SpanningTrees",[&]{return h.count_spanning_trees();});
		bench("Steiner",[&]{return h.steiner_tree({10,11,12,13,14,15,16,17,18,19,20});});
		BenchGraph<> r(170);
		for(int i=0;i<2500;i++) r.add_edge(rnd(r.n),rnd(r.n),1000+rnd(200));
		bench("MinCycle",[&]{return r.min_cycle().value();});
	}
	{
		int n=35000;
		BenchGraph<true> g(n*2+2);
		Bipartite_Matching bm;
		bm.setN(n,n);
		Dinic<ll> din(g.n);
		for(int i=0;i<n;++i){
			g.add_edge(g.n-2,i,1);
			g.add_edge(i+n,g.n-1,1);
			for(int j=0;j<8;++j){
				int v=rnd(n);
				g.add_edge(i,v+n,1);
				bm.add_edge(i+1,v+1);
			}
		}
		for(auto e:g.edges) din.add_edge(e.u,e.v,e.w);
		bench("MaxFlow",[&]{return g.max_flow(g.n-2,g.n-1);});
		bench("Dinic",[&]{return din.flow(g.n-2,g.n-1);});
		bench("Bipartite",[&]{return bm.solve().size();});
	}
	{
		int n=150000;
#ifdef OTOMACHI_TREE_BASIC_HPP
		Tree t(n,0);
#else
		Tree t(n);
#endif
		for(int i=1;i<n;i++) t.add_edge(i,rnd(i),rnd(123));
		bench("HLD",[&]{
			t.hld_init();
			return hash_vec(t.rnk);
		});
		vector<pair<int,int>> pairs(500000);
		for(auto &[a,b]:pairs){
			a=rnd(n);
			b=rnd(n);
		}
		bench("LCA",[&]{
			ull s=0;
			for(auto [u,v]:pairs) s+=t.lca(u,v);
			return s;
		});
		bench("Path",[&]{
			ull s=0;
			for(auto [u,v]:pairs) s+=t.get_path_segments(u,v).size();
			return s;
		});
		bench("VirtualTree",[&]{
			vector<int> v(n);
			iota(v.begin(),v.end(),0);
			shuffle(v.begin(),v.end(),rng);
			v.resize(n/2);
			return hash_vec(t.build_virtual_tree(v).parent);
		});
		bench("Centroid",[&]{return hash_vec(t.centroid_decomposition());});
		bench("DSUonTree",[&]{
			ull ans=0;
			int s=0;
			t.dsu_on_tree([&](int u,int k){s+=k;},[&](int u){ans+=s;});
			return ans;
		});
		bench("TreeHash",[&]{return t.tree_hash();});
		cp::TreeLayout layout(t.parent);
		cp::BinaryLift<ll> bl(layout,vector<ll>(n,1));
		bench("BinaryLift",[&]{
			ull s=0;
			for(auto [u,v]:pairs) s+=bl.query(u,v);
			return s;
		});
		auto light=[](ll &x,int,int,const ll *old,ll now){
			x+=now-(old?*old:0);
		};
		cp::TreeDP dp(layout,vector<ll>(n,1),light);
		bench("TreeDP",[&]{
			ull s=0;
			for(auto [u,v]:pairs){
				dp.modify(u,[](ll &x){++x;});
				s+=dp.query(v);
			}
			return s;
		});
	}
}
