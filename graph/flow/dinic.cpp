// Dinic<long long> f(n); int id=f.add_edge(u,v,c); auto sent=f.flow(s,t);
// 0-based，允许自环和重边。容量类型为非负整数，单次返回的流量不超过 limit。
// flow(s,t,limit) 保留残量，返回本次新增流量。要更换源汇，请先 reset_flow()。
// 非递归阻塞流，O(n²m) 时间、O(n+m) 空间。最大流跑完后用 min_cut(s) 得源侧。
template <class Cap = long long>
class Dinic {
    struct Arc {
        int to;
        Cap left;
    };

    vector<Arc> arcs;
    vector<vector<int>> adj;
    vector<int> level, cur, queue, path;

    bool bfs(int s, int t) {
        fill(level.begin(), level.end(), -1);
        queue.clear();
        queue.push_back(s);
        level[s] = 0;
        for (size_t i = 0; i < queue.size(); ++i) {
            int u = queue[i];
            for (int id : adj[u]) {
                const auto& e = arcs[id];
                if (!e.left || level[e.to] != -1) continue;
                level[e.to] = level[u] + 1;
                if (e.to == t) return true;
                queue.push_back(e.to);
            }
        }
        return false;
    }

public:
    struct Edge {
        int from, to;
        Cap cap, flow;
    };

    explicit Dinic(int n = 0) : adj(n), level(n), cur(n) {}

    void reserve_edges(int m) {
        assert(m >= 0 && m <= INT_MAX / 2);
        arcs.reserve(2 * m);
    }

    int add_edge(int u, int v, Cap cap) {
        assert(0 <= u && u < (int)adj.size() && 0 <= v && v < (int)adj.size());
        assert(cap >= 0 && arcs.size() < INT_MAX - 1);
        int id = arcs.size();
        adj[u].push_back(id);
        adj[v].push_back(id + 1);
        arcs.push_back({v, cap});
        arcs.push_back({u, 0});
        return id / 2;
    }

    Edge get_edge(int id) const {
        assert(id >= 0 && id < (int)arcs.size() / 2);
        const auto &a = arcs[2 * id], &b = arcs[2 * id + 1];
        return {b.to, a.to, Cap(a.left + b.left), b.left};
    }

    void reset_flow() {
        for (size_t i = 0; i < arcs.size(); i += 2) {
            arcs[i].left += arcs[i + 1].left;
            arcs[i + 1].left = 0;
        }
    }

    Cap flow(int s, int t, Cap limit = numeric_limits<Cap>::max()) {
        assert(0 <= s && s < (int)adj.size() && 0 <= t && t < (int)adj.size() && s != t && limit >= 0);
        Cap sent = 0;
        while (sent < limit && bfs(s, t)) {
            fill(cur.begin(), cur.end(), 0);
            path.clear();
            int u = s;
            while (sent < limit) {
                if (u == t) {
                    Cap push = limit - sent;
                    for (int id : path)
                        push = min(push, arcs[id].left);
                    int cut = path.size();
                    for (int i = 0; i < (int)path.size(); ++i) {
                        int id = path[i];
                        arcs[id].left -= push;
                        arcs[id ^ 1].left += push;
                        if (!arcs[id].left) cut = min(cut, i);
                    }
                    sent += push;
                    if (sent == limit) return sent;
                    // 保留第一条饱和边之前的路径，继续从它的起点找出边。
                    u = arcs[path[cut] ^ 1].to;
                    path.resize(cut);
                    continue;
                }
                int& i = cur[u];
                while (i < (int)adj[u].size()) {
                    const auto& e = arcs[adj[u][i]];
                    if (e.left && level[e.to] == level[u] + 1) break;
                    ++i;
                }
                if (i == (int)adj[u].size()) {
                    level[u] = -1;
                    if (u == s) break;
                    u = arcs[path.back() ^ 1].to;
                    path.pop_back();
                } else {
                    path.push_back(adj[u][i]);
                    u = arcs[path.back()].to;
                }
            }
        }
        return sent;
    }

    vector<char> min_cut(int s) const {
        vector<char> seen(adj.size());
        vector<int> q{s};
        seen.at(s) = true;
        for (size_t i = 0; i < q.size(); ++i)
            for (int id : adj[q[i]]) {
                const auto& e = arcs[id];
                if (e.left && !seen[e.to]) {
                    seen[e.to] = true;
                    q.push_back(e.to);
                }
            }
        return seen;
    }
};
