////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/algorithm/max-subarray.cpp
//
////////////////////////////////////////////////////////////////
// Maximum sum over nonempty contiguous subarrays. O(n).
// For int/ll input the answer must fit ll.
// max_subarray<long long,__int128>(a) 可按需指定累加类型。
template <class T, class U = common_type_t<ll, T>>
U max_subarray(const vector<T>& a) {
    assert(!a.empty());
    U s = a[0], ans = s;
    for (size_t i = 1; i < a.size(); i++) {
        s = max(U{}, s) + U(a[i]);
        ans = max(ans, s);
    }
    return ans;
}

// end for algorithm/max-subarray.cpp
/////////////////////////
