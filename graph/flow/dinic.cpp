#ifndef OTOMACHI_GRAPH_FLOW_DINIC_CPP
#define OTOMACHI_GRAPH_FLOW_DINIC_CPP

// Dinic<long long> f(n); int id=f.add_edge(u,v,c); auto sent=f.flow(s,t);
// Dinic(n,1) 令点号和边号从 1 开始，默认从 0 开始。允许自环和重边。容量类型为非负整数，单次返回的流量不超过 limit。
// flow(s,t,limit) 保留残量，返回本次新增流量。要更换源汇，请先 reset_flow()。
// 非递归阻塞流，O(n²m) 时间、O(n+m) 空间。最大流跑完后用 min_cut(s) 得源侧。
template<class Cap=long long>
class Dinic{
	struct Arc{
		int to,rev;
		Cap left;
	};

	// 扫邻接表时顺序读取容量和终点。只有增广和查询原边才需要反查。
	int base;
	vector<pair<int,int>> position;
	vector<vector<Arc>> adj;
	vector<int> level,cur,queue,path;

	bool bfs(int s,int t){
		fill(level.begin(),level.end(),-1);
		queue.clear();
		queue.push_back(s);
		level[s]=0;
		for(size_t i=0;i<queue.size();++i){
			int u=queue[i];
			for(const auto &e:adj[u]){
				if(!e.left||level[e.to]!=-1) continue;
				level[e.to]=level[u]+1;
				if(e.to==t) return true;
				queue.push_back(e.to);
			}
		}
		return false;
	}

public:
	struct Edge{
		int from,to;
		Cap cap,flow;
	};

	explicit Dinic(int n=0,int first=0):base(first){
		assert(0<=n&&n<INT_MAX&&(first==0||first==1));
		adj.resize(n+base);
		level.resize(n+base);
		cur.resize(n+base);
		queue.reserve(n);
	}

	void setN(int n,int first=0){ *this=Dinic(n,first);}

	void reserve_edges(int m){
		assert(m>=0&&m<=INT_MAX/2);
		position.reserve(m);
	}

	int add_edge(int u,int v,Cap cap){
		assert(base<=u&&u<(int)adj.size()&&base<=v&&v<(int)adj.size());
		assert(cap>=0&&position.size()<INT_MAX/2);
		int id=position.size(),i=adj[u].size(),j=adj[v].size();
		position.emplace_back(u,i);
		adj[u].push_back({v,j+(u==v),cap});
		adj[v].push_back({u,i,0});
		return id+base;
	}

	Edge get_edge(int id) const{
		id-=base;
		assert(id>=0&&id<(int)position.size());
		auto [u,i]=position[id];
		const auto &a=adj[u][i];
		const auto &b=adj[a.to][a.rev];
		return {u,a.to,Cap(a.left+b.left),b.left};
	}

	void reset_flow(){
		for(auto [u,i]:position){
			auto &a=adj[u][i];
			auto &b=adj[a.to][a.rev];
			a.left+=b.left;
			b.left=0;
		}
	}

	Cap flow(int s,int t,Cap limit=numeric_limits<Cap>::max()){
		assert(base<=s&&s<(int)adj.size()&&base<=t&&t<(int)adj.size()&&s!=t&&limit>=0);
		Cap sent=0;
		while(sent<limit&&bfs(s,t)){
			fill(cur.begin(),cur.end(),0);
			path.clear();
			int u=s;
			while(sent<limit){
				if(u==t){
					Cap push=limit-sent;
					for(int v:path) push=min(push,adj[v][cur[v]].left);
					int cut=path.size();
					for(int i=0;i<(int)path.size();++i){
						int v=path[i];
						auto &e=adj[v][cur[v]];
						e.left-=push;
						adj[e.to][e.rev].left+=push;
						if(!e.left) cut=min(cut,i);
					}
					sent+=push;
					if(sent==limit) return sent;
					// 保留第一条饱和边之前的路径，继续从它的起点找出边。
					u=path[cut];
					++cur[u];
					path.resize(cut);
					continue;
				}
				int &i=cur[u];
				while(i<(int)adj[u].size()){
					const auto &e=adj[u][i];
					if(e.left&&level[e.to]==level[u]+1) break;
					++i;
				}
				if(i==(int)adj[u].size()){
					level[u]=-1;
					if(u==s) break;
					u=path.back();
					++cur[u];
					path.pop_back();
				} else{
					path.push_back(u);
					u=adj[u][i].to;
				}
			}
		}
		return sent;
	}

	vector<char> min_cut(int s) const{
		assert(base<=s&&s<(int)adj.size());
		vector<char> seen(adj.size());
		vector<int> q{s};
		seen.at(s)=true;
		for(size_t i=0;i<q.size();++i)
			for(const auto &e:adj[q[i]]){
				if(e.left&&!seen[e.to]){
					seen[e.to]=true;
					q.push_back(e.to);
				}
			}
		return seen;
	}
};

#endif
