////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/sprague-grundy.cpp
//
////////////////////////////////////////////////////////////////
// 例：SGTable<int> g; g.add_edge(1,0); auto wins=g.winning_moves(1);
// SG_Game 沿用字符串标签，自定义状态另传哈希与相等比较器。
template <class Label, class Hash = hash<Label>, class Equal = equal_to<Label>>
struct SGTable {
private:
    unordered_map<Label, int, Hash, Equal> id;
    vector<Label> name;
    vector<vector<int>> edg;
    vector<int> sg;
    bool ready = false;

    int node(const Label& s) {
        auto [it, fresh] = id.try_emplace(s, (int)name.size());
        if (!fresh) return it->second;
        assert(name.size() < INT_MAX);
        int u = name.size();
        name.push_back(s);
        edg.emplace_back();
        ready = false;
        return u;
    }

public:
    // Clear the graph and computed values.
    void set() {
        id.clear();
        name.clear();
        edg.clear();
        sg.clear();
        ready = false;
    }

    // Add a directed move u -> v; labels are created automatically.
    void add_edge(const Label& u, const Label& v) {
        int x = node(u), y = node(v);
        edg[x].push_back(y);
        ready = false;
    }

    // Set/replace all moves from s. add(s,{}) creates a terminal node.
    // Referenced labels without their own moves are also terminal nodes.
    void add(const Label& s, const vector<Label>& to) {
        int u = node(s);
        vector<int> e;
        e.reserve(to.size());
        for (auto& t : to)
            e.push_back(node(t));
        edg[u] = move(e);
        ready = false;
    }

    // Compute all SG values in O(n+m) time and space; repeated calls are cached.
    void solve() {
        if (ready) return;
        int n = name.size();
        vector<size_t> deg(n);
        vector<int> q, vis(n + 1, -1);
        q.reserve(n);
        for (auto& e : edg)
            for (int v : e)
                deg[v]++;
        for (int u = 0; u < n; u++)
            if (!deg[u]) q.push_back(u);
        for (int i = 0; i < (int)q.size(); i++)
            for (int v : edg[q[i]])
                if (!--deg[v]) q.push_back(v);
        assert((int)q.size() == n);
        sg.assign(n, 0);
        for (int i = (int)q.size() - 1; i >= 0; i--) {
            int u = q[i];
            for (int v : edg[u])
                vis[sg[v]] = u;
            while (vis[sg[u]] == u)
                sg[u]++;
        }
        ready = true;
    }

    // Query an existing label; automatically recompute after graph changes.
    int get(const Label& s) {
        auto it = id.find(s);
        assert(it != id.end());
        solve();
        return sg[it->second];
    }

    // 返回所有使总异或值为 0 的后继，其余子游戏的 SG 异或为 other。
    vector<Label> winning_moves(const Label& state, int other = 0) {
        solve();
        vector<Label> moves;
        for (int v : edg[id.at(state)])
            if (sg[v] == other) moves.push_back(name[v]);
        return moves;
    }

    // Print each label and its SG value, in the order labels were created.
    void print(ostream& o = cout) {
        solve();
        for (int i = 0; i < (int)name.size(); i++)
            o << name[i] << " = " << sg[i] << '\n';
    }
};

using SG_Game = SGTable<string>;
// end for math/sprague-grundy.cpp
/////////////////////////
// !!!!! DAG only; both players share the moves, and no move means losing. !!!!
