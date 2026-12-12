////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/algorithm/merge-intervals.cpp
//
////////////////////////////////////////////////////////////////
// Union of closed intervals, sorted by left endpoint. O(n log n).
// [1,2] and [2,3] merge; [1,2] and [3,4] stay separate.
// Pass a custom gap predicate for half-open or integer-adjacent intervals.
template <typename T, class Gap = less<>>
vector<pair<T, T>> merge_intervals(vector<pair<T, T>> a, Gap gap = {}) {
    if (!is_sorted(a.begin(), a.end())) sort(a.begin(), a.end());
    size_t n = 0;
    for (const auto& [l, r] : a) {
        assert(l <= r);
        if (!n || gap(a[n - 1].second, l))
            a[n++] = {l, r};
        else
            a[n - 1].second = max(a[n - 1].second, r);
    }
    a.resize(n);
    return a;
}

// end for algorithm/merge-intervals.cpp
/////////////////////////
