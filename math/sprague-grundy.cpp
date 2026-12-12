#ifndef OTOMACHI_MATH_SPRAGUE_GRUNDY_CPP
#define OTOMACHI_MATH_SPRAGUE_GRUNDY_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/sprague-grundy.cpp
//
////////////////////////////////////////////////////////////////
// 例：SGTable<int> g; g.add_edge(1,0); auto wins=g.winning_moves(1);
// SG_Game 沿用字符串标签，自定义状态另传哈希与相等比较器。
template<class Label,class Hash=hash<Label>,class Equal=equal_to<Label>>
struct SGTable{
private:
	unordered_map<Label,int,Hash,Equal> id;
	vector<Label> name;
	vector<vector<int>> edg;
	vector<int> sg;
	bool ready=false;

	int node(const Label &s){
		auto [it,fresh]=id.try_emplace(s,(int)name.size());
		if(!fresh) return it->second;
		assert(name.size()<INT_MAX);
		int u=name.size();
		name.push_back(s);
		edg.emplace_back();
		ready=false;
		return u;
	}

public:
	// 清空图和所有已计算的值。
	void set(){
		id.clear();
		name.clear();
		edg.clear();
		sg.clear();
		ready=false;
	}

	// 添加一步 u -> v，自动创建新标签。
	void add_edge(const Label &u,const Label &v){
		int x=node(u),y=node(v);
		edg[x].push_back(y);
		ready=false;
	}

	// 设置或覆盖 s 的全部后继。add(s,{}) 创建终止状态。
	// 只被引用且没有给出后继的标签也视为终止状态。
	void add(const Label &s,const vector<Label> &to){
		int u=node(s);
		vector<int> e;
		e.reserve(to.size());
		for(auto &t:to) e.push_back(node(t));
		edg[u]=move(e);
		ready=false;
	}

	// 用 O(n+m) 时间和空间求所有 SG 值，重复调用时复用结果。
	void solve(){
		if(ready) return;
		int n=name.size();
		vector<size_t> deg(n);
		vector<int> q;
		q.reserve(n);
		size_t max_deg=0;
		for(const auto &e:edg){
			max_deg=max(max_deg,e.size());
			for(int v:e) deg[v]++;
		}
		// 每个位置的 SG 不超过它的出度，标记表只需覆盖最大出度。
		vector<int> vis(min(max_deg,size_t(n))+1,-1);
		for(int u=0;u<n;u++)
			if(!deg[u]) q.push_back(u);
		for(int i=0;i<(int)q.size();i++)
			for(int v:edg[q[i]])
				if(!--deg[v]) q.push_back(v);
		assert((int)q.size()==n);
		sg.assign(n,0);
		for(int i=(int)q.size()-1;i>=0;i--){
			int u=q[i];
			for(int v:edg[u]) vis[sg[v]]=u;
			while(vis[sg[u]]==u) sg[u]++;
		}
		ready=true;
	}

	// 查询已有标签，图改变后会自动重新计算。
	int get(const Label &s){
		auto it=id.find(s);
		assert(it!=id.end());
		solve();
		return sg[it->second];
	}

	// 返回所有使总异或值为 0 的后继，其余子游戏的 SG 异或为 other。
	vector<Label> winning_moves(const Label &state,int other=0){
		solve();
		vector<Label> moves;
		for(int v:edg[id.at(state)])
			if(sg[v]==other) moves.push_back(name[v]);
		return moves;
	}

	// 按标签创建顺序输出每个标签及其 SG 值。
	void print(ostream &o=cout){
		solve();
		for(int i=0;i<(int)name.size();i++) o<<name[i]<<" = "<<sg[i]<<'\n';
	}
};

using SG_Game=SGTable<string>;
// 仅适用于有向无环图。双方可选操作相同，不能操作者负。

#endif
