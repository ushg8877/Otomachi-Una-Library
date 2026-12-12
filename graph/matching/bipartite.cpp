////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/graph/matching/bipartite.cpp
//
////////////////////////////////////////////////////////////////
struct Bipartite_Matching {
    struct edge {
        int u, v;
    };

    int n = 0, m = 0;
    vector<edge> e;
    vector<int> matchL, matchR;

    void set() {
        n = m = 0;
        e.clear();
        matchL.clear();
        matchR.clear();
    }

    void setN(int _n, int _m) {
        assert(0 <= _n && _n < INT_MAX - 1 && 0 <= _m && _m < INT_MAX);
        set();
        n = _n;
        m = _m;
        matchL.assign(n + 1, 0);
        matchR.assign(m + 1, 0);
    }

    void add_edge(int u, int v) {
        assert(1 <= u && u <= n && 1 <= v && v <= m && e.size() < INT_MAX);
        e.push_back({u, v});
    }

    // Rebuild matching; return pairs ordered by left endpoint.
    // matchL / matchR store partners, 0 if unmatched; left 1..n, right 1..m.
    // Iterative Hopcroft-Karp: O((n+m+E)*sqrt(n+m)) time and O(n+m+E) space.
    vector<pair<int, int>> solve() {
        matchL.assign(n + 1, 0);
        matchR.assign(m + 1, 0);
        vector<int> head(n + 2), to(e.size()), cur(n + 1), level(n + 1), q, path;
        for (auto [u, v] : e)
            head[u + 1]++;
        partial_sum(head.begin(), head.end(), head.begin());
        copy_n(head.begin(), n + 1, cur.begin());
        for (auto [u, v] : e)
            to[cur[u]++] = v;
        q.reserve(n);
        int cnt = 0;
        for (int u = 1; u <= n; u++)
            for (int i = head[u]; i < head[u + 1]; i++)
                if (!matchR[to[i]]) {
                    matchL[u] = to[i];
                    matchR[to[i]] = u;
                    ++cnt;
                    break;
                }
        while (cnt < min(n, m)) {
            fill(level.begin(), level.end(), -1);
            copy_n(head.begin(), n + 1, cur.begin());
            q.clear();
            for (int u = 1; u <= n; ++u)
                if (!matchL[u] && head[u] != head[u + 1]) {
                    level[u] = 0;
                    q.push_back(u);
                }
            int shortest = INT_MAX;
            for (int i = 0; i < (int)q.size(); ++i) {
                int u = q[i];
                if (level[u] >= shortest) break;
                for (int j = head[u]; j < head[u + 1]; ++j) {
                    int w = matchR[to[j]];
                    if (!w)
                        shortest = level[u] + 1;
                    else if (level[w] < 0) {
                        level[w] = level[u] + 1;
                        q.push_back(w);
                    }
                }
            }
            if (shortest == INT_MAX) break;
            for (int root : q)
                if (!level[root] && !matchL[root]) {
                    path.push_back(root);
                    while (!path.empty()) {
                        int u = path.back();
                        if (cur[u] == head[u + 1]) {
                            level[u] = -1;
                            path.pop_back();
                            continue;
                        }
                        int v = to[cur[u]++], w = matchR[v];
                        if (w) {
                            if (level[w] == level[u] + 1 && level[w] < shortest) path.push_back(w);
                        } else if (level[u] + 1 == shortest) {
                            ++cnt;
                            while (!path.empty()) {
                                int x = path.back();
                                path.pop_back();
                                int old = matchL[x];
                                matchL[x] = v;
                                matchR[v] = x;
                                level[x] = -1;
                                v = old;
                            }
                        }
                    }
                }
        }
        vector<pair<int, int>> ans;
        ans.reserve(cnt);
        for (int u = 1; u <= n; u++)
            if (matchL[u]) ans.emplace_back(u, matchL[u]);
        return ans;
    }
};

// end for graph/matching/bipartite.cpp
/////////////////////////
