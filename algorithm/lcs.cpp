////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/algorithm/lcs.cpp
//
////////////////////////////////////////////////////////////////
// Byte strings: O(n*ceil(m/64)); generic sequences: O(n*m), m<=n.
template <typename Seq, typename Other = Seq>
int LCS(const Seq& a, const Other& b) {
    if (a.size() < b.size()) return LCS(b, a);
    assert(b.size() <= INT_MAX);
    size_t l = 0, n = a.size(), m = b.size();
    while (l < m && a[l] == b[l])
        l++;
    while (l < m && a[n - 1] == b[m - 1]) {
        n--;
        m--;
    }
    int ans = l + (b.size() - m);
    if (l == m) return ans;
    using T = decay_t<decltype(b[0])>;
    if constexpr (is_same_v<T, decay_t<decltype(a[0])>> &&
                  (is_same_v<T, char> || is_same_v<T, unsigned char> || is_same_v<T, signed char>)) {
        if (m - l >= 64) {
            using ull = unsigned long long;
            size_t w = (m - l + 63) / 64;
            vector<ull> mask[256], d(w);
            for (size_t j = l; j < m; j++) {
                auto& v = mask[(unsigned char)b[j]];
                if (v.empty()) v.resize(w);
                v[(j - l) / 64] |= 1ULL << ((j - l) % 64);
            }
            // Each set bit marks a column where the DP row increases.
            for (size_t i = l; i < n; i++) {
                const auto& v = mask[(unsigned char)a[i]];
                if (v.empty()) continue;
                ull carry = 1, borrow = 0;
                for (size_t j = 0; j < w; j++) {
                    ull old = d[j], x = old | v[j], y = (old << 1) | carry;
                    d[j] = x & ~(x - y - borrow);
                    carry = old >> 63;
                    borrow = x < y || (borrow && x == y);
                }
            }
            for (ull x : d)
                ans += __builtin_popcountll(x);
            return ans;
        }
    }
    vector<int> d(m - l + 1);
    for (size_t i = l; i < n; i++) {
        int pre = 0;
        for (size_t j = 0; j < m - l; j++) {
            int old = d[j + 1];
            if (a[i] == b[l + j])
                d[j + 1] = pre + 1;
            else
                d[j + 1] = max(old, d[j]);
            pre = old;
        }
    }
    return ans + d.back();
}

// end for algorithm/lcs.cpp
/////////////////////////
