////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/generalized-suffix-automaton.cpp
//
////////////////////////////////////////////////////////////////
// 默认小写字母。数字串可用 DenseGSAM<10,'0'>，连续字节可用 DenseGSAM<256,0>。
// 旧字符串接口保留前导空格。状态号从 0 开始，转移表按字符集大小分配。
template <int Sigma = 26, int First = 'a'>
struct DenseGSAM {
    static_assert(Sigma > 0 && First >= 0 && First + Sigma <= 256);

    static int symbol(char c) {
        int x = static_cast<unsigned char>(c) - First;
        assert(0 <= x && x < Sigma);
        return x;
    }

    int n = 0, tot = 0;
    ll strings = 0;
    bool built = false;
    vector<array<int, Sigma>> ch;
    vector<int> fail, len;
    vector<ll> cnt, siz;

    DenseGSAM() { set(); }

    void set(int m = 0) {
        assert(0 <= m && m < (INT_MAX - 1) / 2);
        n = tot = 0;
        strings = 0;
        built = false;
        ch.assign(1, {});
        fail.assign(1, -1);
        len.assign(1, 0);
        cnt.assign(1, 0);
        siz.clear();
        ch.reserve(2 * m + 1);
        fail.reserve(2 * m + 1);
        len.reserve(2 * m + 1);
        cnt.reserve(2 * m + 1);
    }

    int new_node() {
        assert(tot < INT_MAX - 1);
        ch.push_back({});
        fail.push_back(0);
        len.push_back(0);
        cnt.push_back(0);
        return ++tot;
    }

    int clone(int x, int l) {
        assert(tot < INT_MAX - 1);
        ch.push_back(ch[x]);
        fail.push_back(fail[x]);
        len.push_back(l);
        cnt.push_back(0);
        return ++tot;
    }

    int extend(int p, int c) {
        assert(0 <= p && p <= tot && 0 <= c && c < Sigma);
        built = false;
        n = max(n, len[p] + 1);
        if (ch[p][c]) {
            int q = ch[p][c];
            if (len[q] == len[p] + 1) return q;
            int r = clone(q, len[p] + 1);
            while (p != -1 && ch[p][c] == q)
                ch[p][c] = r, p = fail[p];
            fail[q] = r;
            return r;
        }
        int cur = new_node();
        len[cur] = len[p] + 1;
        while (p != -1 && !ch[p][c])
            ch[p][c] = cur, p = fail[p];
        if (p == -1)
            fail[cur] = 0;
        else {
            int q = ch[p][c];
            if (len[q] == len[p] + 1)
                fail[cur] = q;
            else {
                int r = clone(q, len[p] + 1);
                while (p != -1 && ch[p][c] == q)
                    ch[p][c] = r, p = fail[p];
                fail[q] = fail[cur] = r;
            }
        }
        return cur;
    }

    // String has a leading space and letters in the configured alphabet.
    int insert(const string& s) {
        assert(!s.empty() && s[0] == ' ' && s.size() < INT_MAX);
        int u = 0;
        n = max(n, (int)s.size() - 1);
        strings++;
        built = false;
        for (int i = 1; i < (int)s.size(); i++) {

            u = extend(u, symbol(s[i]));
            cnt[u]++;
        }
        return u;
    }

    void build() {
        if (built) return;
        vector<int> c(n + 1), q(tot + 1);
        siz = cnt;
        for (int i = 0; i <= tot; i++)
            c[len[i]]++;
        for (int i = 1; i <= n; i++)
            c[i] += c[i - 1];
        for (int i = 0; i <= tot; i++)
            q[--c[len[i]]] = i;
        for (int i = tot; i; i--)
            siz[fail[q[i]]] += siz[q[i]];
        siz[0] += strings;
        built = true;
    }

    int find(const string& s) const {
        assert(!s.empty() && s[0] == ' ' && s.size() < INT_MAX);
        int u = 0;
        for (int i = 1; i < (int)s.size(); i++) {

            u = ch[u][symbol(s[i])];
            if (!u) return -1;
        }
        return u;
    }

    // Count occurrences over all inserted strings, including repetitions.
    ll count(const string& s) const {
        assert(built);
        int u = find(s);
        return u == -1 ? 0 : siz[u];
    }

    ll distinct() const {
        ll ans = 0;
        for (int i = 1; i <= tot; i++)
            ans += len[i] - len[fail[i]];
        return ans;
    }
};

using GSAM = DenseGSAM<>;
// end for string/generalized-suffix-automaton.cpp
/////////////////////////
// !!!!! Insert every string before build(). !!!!
