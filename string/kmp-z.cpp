////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/kmp-z.cpp
//
////////////////////////////////////////////////////////////////
// 省略 off 时兼容 1-based 前导空格。普通字符串和整数序列传 off=0。
// border(s,0)[i] 是 s[0..i] 的最长真 border 长度。
template <class Seq>
vector<int> border(const Seq& s, int off) {
    assert((off == 0 || off == 1) && s.size() >= size_t(off) && s.size() <= INT_MAX);
    vector<int> pi(s.size());
    for (int i = off + 1, j = 0; i < int(s.size()); ++i) {
        while (j && !(s[off + j] == s[i]))
            j = pi[off + j - 1];
        if (s[off + j] == s[i]) ++j;
        pi[i] = j;
    }
    return pi;
}

// 旧版 z[1]=0。off=0 时令 z[0]=n，空序列返回空表。
template <class Seq>
vector<int> z_function(const Seq& s, int off) {
    assert((off == 0 || off == 1) && s.size() >= size_t(off) && s.size() <= INT_MAX);
    int n = int(s.size());
    vector<int> z(n);
    if (!off && n) z[0] = n;
    for (int i = off + 1, l = off, r = off; i < n; ++i) {
        if (i < r) z[i] = min(r - i, z[off + i - l]);
        while (i + z[i] < n && s[off + z[i]] == s[i + z[i]])
            ++z[i];
        if (i + z[i] > r) {
            l = i;
            r = i + z[i];
        }
    }
    return z;
}

// 包括重叠匹配。空模式在每个间隙出现一次，返回位置与 off 一致。
template <class Text, class Pattern>
vector<int> kmp_find(const Text& s, const Pattern& pattern, int off = 0) {
    assert((off == 0 || off == 1) && s.size() >= size_t(off) && pattern.size() >= size_t(off));
    int m = int(pattern.size()) - off;
    if (!m) {
        vector<int> hits(s.size() - off + 1);
        iota(hits.begin(), hits.end(), off);
        return hits;
    }
    auto pi = border(pattern, off);
    vector<int> hits;
    for (int i = off, j = 0; i < int(s.size()); ++i) {
        while (j && !(s[i] == pattern[off + j]))
            j = pi[off + j - 1];
        if (s[i] == pattern[off + j]) ++j;
        if (j == m) {
            hits.push_back(i + 1 - m);
            j = pi[off + j - 1];
        }
    }
    return hits;
}

inline vector<int> border(const string& s) {
    return border(s, 1);
}

inline vector<int> z_function(const string& s) {
    return z_function(s, 1);
}

inline vector<int> border(const char* s, int off) {
    return border(string_view(s), off);
}

inline vector<int> z_function(const char* s, int off) {
    return z_function(string_view(s), off);
}

template <class Text>
vector<int> kmp_find(const Text& s, const char* p, int off = 0) {
    return kmp_find(s, string_view(p), off);
}

template <class Pattern>
vector<int> kmp_find(const char* s, const Pattern& p, int off = 0) {
    return kmp_find(string_view(s), p, off);
}

inline vector<int> kmp_find(const char* s, const char* p, int off = 0) {
    return kmp_find(string_view(s), string_view(p), off);
}

// end for string/kmp-z.cpp
/////////////////////////
