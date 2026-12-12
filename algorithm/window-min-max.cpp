////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/algorithm/window-min-max.cpp
//
////////////////////////////////////////////////////////////////
// One extremum per length-k window. No full window gives {}. O(n).
// Project 在队首下标上执行，等值时保留最右下标。
template <class T, class F, class Project>
auto window_project(const vector<T>& a, int k, F cmp, Project project) {
    using R = decay_t<decltype(project(0))>;
    assert(k > 0 && a.size() <= INT_MAX);
    if (k > (int)a.size()) return vector<R>{};
    deque<int> q;
    vector<R> b;
    b.reserve(a.size() - k + 1);
    for (int i = 0; i < (int)a.size(); i++) {
        if (!q.empty() && q.front() <= i - k) q.pop_front();
        while (!q.empty() && !cmp(a[q.back()], a[i]))
            q.pop_back();
        q.push_back(i);
        if (i >= k - 1) b.push_back(project(q.front()));
    }
    return b;
}

template <class T, class F>
vector<int> window_arg_extreme(const vector<T>& a, int k, F cmp) {
    return window_project(a, k, cmp, [](int i) { return i; });
}

template <class T, class F>
vector<T> window_extreme(const vector<T>& a, int k, F cmp) {
    return window_project(a, k, cmp, [&](int i) -> decltype(auto) { return a[i]; });
}

template <typename T>
vector<T> window_min(const vector<T>& a, int k) {
    return window_extreme(a, k, less<T>());
}

template <typename T>
vector<T> window_max(const vector<T>& a, int k) {
    return window_extreme(a, k, greater<T>());
}

// end for algorithm/window-min-max.cpp
/////////////////////////
