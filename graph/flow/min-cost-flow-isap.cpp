//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/flow/min-cost-flow-isap.cpp
//
//////////////////////////////////////////////////////////////////
struct Cost_Flow_Graph {
private:
    static constexpr __int128 inf = (__int128)1 << 120;

    struct edge {
        int v;
        ll w, c;
    };

    vector<edge> e = vector<edge>(2);
    bool is_flowed = false;
    int n = 0, m = 1, S = 0, T = 0;
    ll ans = 0, cost = 0;
    vector<int> pre{0}, dep, cur, q, cnt, pos, adj;
    vector<char> ok, vis;
    vector<ll> lim, rem;
    vector<__int128> h{0}, dis{0};

    // Initial potentials: O(n*m), distances use __int128.
    void SPFA() {
        fill(h.begin(), h.end(), 0);
        bool neg = false;
        for (int i = 2; i <= m; i++)
            if (e[i].w && e[i].c < 0) {
                neg = true;
                break;
            }
        if (!neg) return;
        vector<int> cnt(n + 1);
        vector<char> inq(n + 1, true);
        queue<int> q;
        for (int i = 1; i <= n; i++)
            q.push(i);
        while (!q.empty()) {
            int u = q.front();
            q.pop();
            inq[u] = false;
            for (int i = pos[u]; i < pos[u + 1]; i++) {
                int id = adj[i];
                if (!e[id].w) continue;
                int v = e[id].v;
                if (h[v] <= h[u] + e[id].c) continue;
                h[v] = h[u] + e[id].c;
                cnt[v] = cnt[u] + 1;
                if (cnt[v] >= n) throw domain_error("negative cost cycle");
                if (!inq[v]) inq[v] = true, q.push(v);
            }
        }
    }

    bool Dijkstra() {
        fill(dis.begin(), dis.end(), inf);
        dis[S] = 0;
        fill(vis.begin(), vis.end(), false);
        priority_queue<pair<__int128, int>, vector<pair<__int128, int>>, greater<pair<__int128, int>>> heap;
        int top = 0;
        q[top++] = S;
        while (top || !heap.empty()) {
            int u;
            if (top)
                u = q[--top];
            else {
                u = heap.top().second;
                heap.pop();
            }
            if (vis[u]) continue;
            vis[u] = true;
            __int128 d = dis[u];
            if (u == T) break;
            for (int i = pos[u]; i < pos[u + 1]; i++) {
                int id = adj[i];
                if (!e[id].w) continue;
                int v = e[id].v;
                __int128 w = e[id].c + h[u] - h[v];
                assert(w >= 0);
                if (dis[v] <= d + w) continue;
                dis[v] = d + w;
                // Zero reduced cost: settle at the current distance without a heap.
                if (!w)
                    q[top++] = v;
                else
                    heap.push({dis[v], v});
            }
        }
        if (!vis[T]) return false;
        for (int i = 1; i <= n; i++)
            h[i] += min(dis[i], dis[T]);
        return true;
    }

    void build() {
        pos.assign((size_t)n + 2, 0);
        adj.resize(m - 1);
        for (int id = 2; id <= m; id++)
            pos[e[id ^ 1].v]++;
        partial_sum(pos.begin(), pos.end(), pos.begin());
        for (int id = 2; id <= m; id++)
            adj[--pos[e[id ^ 1].v]] = id;
    }

    ll augment() {
        // Reverse BFS and gap only use edges with zero reduced cost.
        for (int id = 2; id <= m; id += 2)
            ok[id] = ok[id ^ 1] = (h[e[id].v] == h[e[id ^ 1].v] + e[id].c);
        fill(dep.begin(), dep.end(), n);
        dep[T] = 0;
        int l = 0, r = 0;
        q[r++] = T;
        while (l < r) {
            int u = q[l++];
            for (int i = pos[u]; i < pos[u + 1]; i++) {
                int id = adj[i], v = e[id].v;
                if (dep[v] != n || !ok[id] || !e[id ^ 1].w) continue;
                dep[v] = dep[u] + 1;
                q[r++] = v;
            }
        }
        if (dep[S] == n) return 0;
        fill(cnt.begin(), cnt.end(), 0);
        for (int u = 1; u <= n; u++)
            ++cnt[dep[u]];
        cur = pos;
        int u = S;
        bool stop = false;
        lim[u] = rem[u] = LLONG_MAX;
        while (true) {
            if (u == T) rem[u] = 0;
            int& i = cur[u];
            while (!stop && rem[u] && i < pos[u + 1]) {
                int id = adj[i], v = e[id].v;
                if (e[id].w && ok[id] && dep[u] == dep[v] + 1) break;
                ++i;
            }
            if (!stop && rem[u] && i == pos[u + 1]) {
                int d = n;
                // The incoming reverse edge also gains the flow sent below.
                if (u != S && lim[u] != rem[u]) d = min(d, dep[e[pre[u] ^ 1].v] + 1);
                for (int j = pos[u]; j < pos[u + 1]; j++) {
                    int id = adj[j];
                    if (e[id].w && ok[id]) d = min(d, dep[e[id].v] + 1);
                }
                stop = (--cnt[dep[u]] == 0);
                dep[u] = d;
                ++cnt[d];
                cur[u] = pos[u];
                if (u == S) {
                    if (d == n) stop = true;
                    if (!stop) continue;
                }
            } else if (!stop && rem[u]) {
                int id = adj[i], v = e[id].v;
                pre[v] = id;
                lim[v] = rem[v] = min(rem[u], e[id].w);
                u = v;
                continue;
            }
            // Unwind partial pushes as well when gap terminates the search.
            ll f = lim[u] - rem[u];
            if (u == S) return f;
            int id = pre[u];
            u = e[id ^ 1].v;
            e[id].w -= f;
            e[id ^ 1].w += f;
            rem[u] -= f;
            if (rem[u]) ++cur[u];
        }
    }

public:
    void set() {
        n = S = T = 0;
        m = 1;
        ans = cost = 0;
        is_flowed = false;
        e.assign(2, {});
        dep.clear();
        cur.clear();
        q.clear();
        cnt.clear();
        pos.clear();
        adj.clear();
        ok.clear();
        vis.clear();
        lim.clear();
        rem.clear();
        pre.assign(1, 0);
        h.assign(1, 0);
        dis.assign(1, 0);
    }

    // Preallocate residual arcs. Call after setN and before adding edges.
    void reserve_edges(int count) {
        assert(0 <= count && count < INT_MAX / 2 - 1);
        e.reserve(2ULL * count + 4);
    }

    void setN(int _n) {
        assert(0 <= _n && _n < INT_MAX);
        set();
        n = _n;
        pre.assign(n + 1, 0);
        h.assign(n + 1, 0);
        dis.assign(n + 1, 0);
    }

    void setST(int _S, int _T) {
        assert(1 <= min(_S, _T) && max(_S, _T) < INT_MAX && _S != _T);
        if (S == _S && T == _T) return;
        S = _S;
        T = _T;
        n = max({n, S, T});
        pre.resize(n + 1);
        h.resize(n + 1);
        dis.resize(n + 1);
        is_flowed = false;
    }

    int new_node() {
        assert(n < INT_MAX - 1);
        ++n;
        pre.push_back(0);
        h.push_back(0);
        dis.push_back(0);
        is_flowed = false;
        return n;
    }

    ll edge_flow(int id) const {
        assert(2 <= id && id <= m && id % 2 == 0);
        return e[id ^ 1].w;
    }

    struct Edge {
        int u, v;
        ll cap, flow, cost;
    };

    Edge get_edge(int id) const {
        assert(2 <= id && id <= m && id % 2 == 0);
        return {e[id ^ 1].v, e[id].v, e[id].w + e[id ^ 1].w, e[id ^ 1].w, e[id].c};
    }

    // Edges are in insertion order; use the id returned by add_edge to query.
    vector<Edge> edges() const {
        vector<Edge> a;
        a.reserve(m / 2);
        for (int id = 2; id <= m; id += 2)
            a.push_back(get_edge(id));
        return a;
    }

    int add_edge(int u, int v, ll w, ll c) {
        assert(1 <= min(u, v) && max(u, v) <= n && w >= 0 && c != LLONG_MIN);
        assert(m & 1);
        is_flowed = false;
        assert(m < INT_MAX - 2);
        e.push_back({v, w, c});
        e.push_back({u, 0, -c});
        m += 2;
        return m - 1;
    }

    // Return {flow,cost}; editing the graph makes the next solve start over.
    // Negative edge costs are allowed; flow and total cost must fit ll.
    // Each cost phase: O(n*n*m+(n+m)*log(n+m+2)); O(n+m) space.
    pair<ll, ll> min_cost_flow() {
        assert(1 <= min(S, T) && max(S, T) <= n && S != T);
        if (is_flowed) return {ans, cost};
        for (int i = 2; i <= m; i += 2)
            e[i].w += e[i ^ 1].w, e[i ^ 1].w = 0;
        ans = cost = 0;
        build();
        SPFA();
        dep.resize(n + 1);
        cur.resize(n + 1);
        q.resize(n + 1);
        lim.resize(n + 1);
        rem.resize(n + 1);
        cnt.resize(n + 1);
        ok.resize(m + 1);
        vis.resize(n + 1);
        while (Dijkstra()) {
            ll f = augment();
            assert(f > 0);
            __int128 c = h[T] - h[S];
            assert(ans <= LLONG_MAX - f);
            assert(c >= ((__int128)LLONG_MIN - cost) / f && c <= ((__int128)LLONG_MAX - cost) / f);
            ans += f;
            cost = (ll)(cost + c * f);
        }
        is_flowed = true;
        return {ans, cost};
    }
};

// end for graph/flow/min-cost-flow-isap.cpp
/////////////////////////
// !!!!! The input graph must have no negative cost cycle. !!!!
