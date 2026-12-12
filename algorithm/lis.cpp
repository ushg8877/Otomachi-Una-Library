////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/algorithm/lis.cpp
//
////////////////////////////////////////////////////////////////
// LIS length. strict=false allows equal neighbors. O(n log n).
template <class Seq, class Compare = less<>>
int lis_length(const Seq& a, bool strict = true, Compare comp = {}) {
    vector<typename Seq::value_type> d;
    for (const auto& x : a) {
        if (d.empty() || (strict ? comp(d.back(), x) : !comp(x, d.back()))) {
            d.push_back(x);
            continue;
        }
        auto it =
            strict ? lower_bound(d.begin(), d.end(), x, comp) : upper_bound(d.begin(), d.end(), x, comp);
        *it = x;
    }
    assert(d.size() <= INT_MAX);
    return d.size();
}

template <typename T>
int LIS(const vector<T>& a, bool strict = true) {
    return lis_length(a, strict);
}

// end for algorithm/lis.cpp
/////////////////////////
