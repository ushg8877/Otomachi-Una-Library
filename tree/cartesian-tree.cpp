////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/tree/cartesian-tree.cpp
//
////////////////////////////////////////////////////////////////
// O(n); 0-based child indices, -1 if absent. Equal values keep the earlier
// index above the later one; root is the first minimum. Empty input is valid.
// cartesian(a, greater<>{}) builds a max Cartesian tree with the same tie rule.
template <typename T, class Compare = less<>>
pair<vector<int>, vector<int>> cartesian(const vector<T>& a, Compare before = {}) {
    assert(a.size() < (size_t)INT_MAX);
    int n = a.size();
    vector<int> ls(n, -1), rs(n, -1), st;
    st.reserve(n);
    for (int i = 0; i < n; i++) {
        int last = -1;
        while (!st.empty() && before(a[i], a[st.back()])) {
            last = st.back();
            st.pop_back();
        }
        ls[i] = last;
        if (!st.empty()) rs[st.back()] = i;
        st.push_back(i);
    }
    return {move(ls), move(rs)};
}

// end for tree/cartesian-tree.cpp
/////////////////////////
