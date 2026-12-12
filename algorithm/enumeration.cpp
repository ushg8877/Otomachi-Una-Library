// 小规模打表：带 visit 的重载逐项回调，不保存全部结果；省略 visit 则返回 vector。
// 整数划分按非增序给出每个方案，n=0 时唯一方案是空划分。
template <class Visit>
void enum_partitions(int n, Visit&& visit) {
    assert(n >= 0);
    vector<int> part;
    part.reserve(n);
    auto search = [&](auto&& self, int left, int cap) -> void {
        if (!left) {
            visit(as_const(part));
            return;
        }
        for (int x = min(left, cap); x >= 1; --x) {
            part.push_back(x);
            self(self, left - x, x);
            part.pop_back();
        }
    };
    search(search, n, n);
}

inline vector<vector<int>> enum_partitions(int n) {
    vector<vector<int>> out;
    enum_partitions(n, [&](const auto& a) { out.push_back(a); });
    return out;
}

// 依次枚举 mask 的所有子集，含 mask 和 0，按数值降序。
template <class Visit>
void enum_subsets(unsigned long long mask, Visit&& visit) {
    for (auto sub = mask;; sub = (sub - 1) & mask) {
        visit(sub);
        if (!sub) break;
    }
}

inline vector<unsigned long long> enum_subsets(unsigned long long mask) {
    vector<unsigned long long> out;
    enum_subsets(mask, [&](auto sub) { out.push_back(sub); });
    return out;
}

// Gosper's hack：按数值升序枚举 n 位中恰选 k 位的掩码，0<=n<=64。
template <class Visit>
void enum_k_subsets(int n, int k, Visit&& visit) {
    assert(0 <= n && n <= 64);
    if (k < 0 || k > n) return;
    if (!k) {
        visit(0ULL);
        return;
    }
    if (k == 64) {
        visit(~0ULL);
        return;
    }
    auto sub = (1ULL << k) - 1;
    while (n == 64 || sub < (1ULL << n)) {
        visit(sub);
        auto low = sub & -sub, next = sub + low;
        if (!next) break;
        sub = next | (((next ^ sub) / low) >> 2);
    }
}
