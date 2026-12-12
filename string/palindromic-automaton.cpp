////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/palindromic-automaton.cpp
//
////////////////////////////////////////////////////////////////
// 默认小写字母。数字串可用 DensePAM<10,'0'>，连续字节可用 DensePAM<256,0>。
// 旧字符串接口保留前导空格。状态号从 0 开始，转移表按字符集大小分配。
template <int Sigma = 26, int First = 'a'>
struct DensePAM {
    static_assert(Sigma > 0 && First >= 0 && First + Sigma <= 256);

    static int symbol(char c) {
        int x = static_cast<unsigned char>(c) - First;
        assert(0 <= x && x < Sigma);
        return x;
    }

    int n = 0, tot = 1, lst = 0;
    string s;
    vector<array<int, Sigma>> ch;
    vector<int> len, fail, num, pos, siz;

    DensePAM() { set(); }

    void set(int m = 0) {
        assert(0 <= m && m < INT_MAX - 2);
        n = 0;
        tot = 1;
        lst = 0;
        s = " ";
        ch.assign(2, {});
        len = {0, -1};
        fail = {1, 1};
        num.assign(2, 0);
        pos.assign(2, 0);
        siz.assign(2, 0);
        s.reserve(m + 1);
        ch.reserve(m + 2);
        len.reserve(m + 2);
        fail.reserve(m + 2);
        num.reserve(m + 2);
        pos.reserve(m + 2);
        siz.reserve(m + 2);
    }

    int get_fail(int u) const {
        while (n - len[u] - 1 == 0 || s[n - len[u] - 1] != s[n])
            u = fail[u];
        return u;
    }

    // Append one letter; return the longest palindromic suffix node.
    int extend(char c) {
        assert(n < INT_MAX - 3);
        s += c;
        n++;
        int x = symbol(c);
        int u = get_fail(lst);
        if (!ch[u][x]) {
            int v = ++tot;
            ch.push_back({});
            len.push_back(len[u] + 2);
            fail.push_back(len[v] == 1 ? 0 : ch[get_fail(fail[u])][x]);
            num.push_back(num[fail[v]] + 1);
            pos.push_back(n);
            siz.push_back(0);
            ch[u][x] = v;
        }
        lst = ch[u][x];
        siz[lst]++;
        return lst;
    }

    // Leading space and letters in the configured alphabet; O(n) time / space.
    // Nodes 0,1 are virtual; real nodes 2..tot. len/fail/num/pos store
    // length, suffix link, suffix count and first occurrence end.
    void build(const string& S) {
        assert(!S.empty() && S[0] == ' ' && S.size() < INT_MAX - 2);
        if (&S == &s) {
            build(string(S));
            return;
        }
        set((int)S.size() - 1);
        for (int i = 1; i < (int)S.size(); i++)
            extend(S[i]);
    }

    // Occurrence counts; repeatable, O(n).
    vector<int> count() const {
        vector<int> cnt = siz;
        for (int u = tot; u >= 2; u--)
            cnt[fail[u]] += cnt[u];
        cnt[0] = cnt[1] = 0;
        return cnt;
    }
};

using PAM = DensePAM<>;
// end for string/palindromic-automaton.cpp
/////////////////////////
