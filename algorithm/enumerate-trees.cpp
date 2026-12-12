// 枚举点号 0..n-1 的所有标号树。每棵树恰好一次，n>=2 时共 n^(n-2) 棵。
// 流式用法 enum_trees(n,[&](Tree& t){ t.hld_init(0); ... }); 回调结束后 t 失效。
template <class Visit>
void enum_trees(int n, Visit&& visit) {
    assert(n >= 1);
    vector<int> code(max(0, n - 2));
    for (;;) {
        auto tree = Tree::from_prufer(code, n);
        visit(tree);
        int pos = 0;
        while (pos < (int)code.size() && ++code[pos] == n)
            code[pos++] = 0;
        if (pos == (int)code.size()) break;
    }
}

inline vector<Tree> enum_trees(int n) {
    vector<Tree> out;
    enum_trees(n, [&](Tree& t) { out.push_back(move(t)); });
    return out;
}

// !!!!! 先粘贴 tree/tree-basic.cpp。只需边集时可逐棵读取 t.adj。 !!!!
