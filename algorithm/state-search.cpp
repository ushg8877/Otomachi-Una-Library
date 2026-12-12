// 有限状态空间打表。next_fn(s) 返回可直接到达的状态序列，State 支持 operator<。
// auto b = state_bfs(start, next_fn); b.dist.at(t) 是最少步数，b.path_to(t) 还原路径。
template <class State>
struct StateBFS {
    map<State, int> dist;
    map<State, State> parent; // 起点没有前驱

    vector<State> path_to(State t) const {
        if (!dist.count(t)) return {};
        vector<State> path{t};
        while (true) {
            auto it = parent.find(t);
            if (it == parent.end()) break;
            t = it->second;
            path.push_back(t);
        }
        reverse(path.begin(), path.end());
        return path;
    }
};

// 只需一个目标时传 stop，首次出队即返回，dist 是此时已发现的状态。
// 例：auto b=state_bfs(start,next_fn,[&](const auto& s){return s==goal;});
template <class State, class Next, class Stop>
StateBFS<State> state_bfs(State start, Next&& next_fn, Stop&& stop) {
    StateBFS<State> res;
    // map 插入不使迭代器失效。队列不再保存字符串等大型状态的副本。
    using Cursor = typename map<State, int>::const_iterator;
    queue<Cursor> q;
    q.push(res.dist.emplace(move(start), 0).first);
    while (!q.empty()) {
        const auto& [s, d] = *q.front();
        q.pop();
        if (stop(s)) break;
        for (const auto& t : next_fn(s)) {
            auto [pos, fresh] = res.dist.try_emplace(t, d + 1);
            if (!fresh) continue;
            res.parent.emplace(t, s);
            q.push(pos);
        }
    }
    return res;
}

template <class State, class Next>
StateBFS<State> state_bfs(State start, Next&& next_fn) {
    return state_bfs(move(start), forward<Next>(next_fn), [](const State&) { return false; });
}

template <class State, class Next>
set<State> state_reachable(State start, Next&& next_fn) {
    set<State> seen;
    vector<typename set<State>::iterator> stack{seen.insert(move(start)).first};
    while (!stack.empty()) {
        const State& s = *stack.back();
        stack.pop_back();
        for (const auto& t : next_fn(s)) {
            auto [pos, fresh] = seen.insert(t);
            if (fresh) stack.push_back(pos);
        }
    }
    return seen;
}

// 无偏博弈，无路可走者负。每个可达状态只展开一次；遇到有向环抛出异常。
// auto g = sg_solver(start,next_fn); g.sg.at(s), g.is_winning(s), g.find_winning_moves(s)。
template <class State>
struct StateSG {
    map<State, int> sg;
    map<State, vector<State>> moves;

    bool is_winning(const State& s) const { return sg.at(s) != 0; }

    vector<State> find_winning_moves(const State& s) const {
        vector<State> ans;
        for (auto& t : moves.at(s))
            if (!is_winning(t)) ans.push_back(t);
        return ans;
    }
};

template <class State, class Next>
StateSG<State> sg_solver(State start, Next&& next_fn) {
    StateSG<State> g;
    vector<pair<typename map<State, vector<State>>::iterator, size_t>> stack;
    vector<char> used;
    auto enter = [&](const State& s) {
        auto pos = g.moves.try_emplace(s).first;
        decltype(auto) to = next_fn(s);
        if constexpr (is_same_v<decltype(to), vector<State>>)
            pos->second = move(to);
        else
            pos->second.assign(begin(to), end(to));
        stack.emplace_back(pos, 0);
    };
    enter(start);
    while (!stack.empty()) {
        auto& [entry, pos] = stack.back();
        const auto& [s, to] = *entry;
        if (pos < to.size()) {
            const auto& t = to[pos++];
            if (g.sg.count(t)) continue;
            if (g.moves.count(t)) throw invalid_argument("SG requires an acyclic game");
            enter(t);
        } else {
            used.assign(to.size() + 1, 0);
            for (const auto& t : to) {
                int x = g.sg.at(t);
                if ((size_t)x < used.size()) used[x] = true;
            }
            int mex = 0;
            while (used[mex])
                ++mex;
            g.sg.emplace(s, mex);
            stack.pop_back();
        }
    }
    return g;
}

// !!!!! 状态数 V、转移数 E：比较次数 O((V+E) log(V+1))。字符串等状态还需计入复制和比较开销。 !!!!
