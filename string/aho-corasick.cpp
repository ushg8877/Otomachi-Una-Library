////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/aho-corasick.cpp
//
////////////////////////////////////////////////////////////////
// 默认小写字母。数字串可用 DenseAC<10,'0'>，连续字节可用 DenseAC<256,0>。
// 旧字符串接口保留前导空格。状态号从 0 开始，转移表按字符集大小分配。
template <int Sigma = 26, int First = 'a'>
struct DenseAC {
    static_assert(Sigma > 0 && First >= 0 && First + Sigma <= 256);

    static int symbol(char c) {
        int x = static_cast<unsigned char>(c) - First;
        assert(0 <= x && x < Sigma);
        return x;
    }

    int tot = 0;
    bool built = false;
    vector<array<int, Sigma>> ch;
    vector<int> fail, q;

    DenseAC() { set(); }

    void set(int m = 0) {
        assert(0 <= m && m < INT_MAX - 1);
        tot = 0;
        built = false;
        ch.assign(1, {});
        fail.assign(1, 0);
        q.clear();
        ch.reserve(m + 1);
        fail.reserve(m + 1);
    }

    int new_node() {
        assert(tot < INT_MAX - 1);
        ch.push_back({});
        fail.push_back(0);
        return ++tot;
    }

    // Pattern has a leading space and letters in the configured alphabet; save the returned id.
    int insert(const string& s) {
        assert(!built && !s.empty() && s[0] == ' ' && s.size() < INT_MAX);
        int u = 0;
        for (int i = 1; i < (int)s.size(); i++) {
            int c = symbol(s[i]);
            if (!ch[u][c]) {
                int v = new_node();
                ch[u][c] = v;
            }
            u = ch[u][c];
        }
        return u;
    }

    void build() {
        if (built) return;
        q.clear();
        q.reserve(tot + 1);
        q.push_back(0);
        // 按 BFS 顺序补齐失配转移，父状态比子状态先就绪。每条表项只访问一次。
        for (int c = 0; c < Sigma; ++c)
            if (ch[0][c]) q.push_back(ch[0][c]);
        for (size_t i = 1; i < q.size(); ++i) {
            int u = q[i];
            const auto& fallback = ch[fail[u]];
            for (int c = 0; c < Sigma; ++c) {
                int v = ch[u][c];
                if (v) {
                    fail[v] = fallback[c];
                    q.push_back(v);
                } else
                    ch[u][c] = fallback[c];
            }
        }
        built = true;
    }

    int step(int u, char c) const {
        assert(built && 0 <= u && u <= tot);
        return ch[u][symbol(c)];
    }

    vector<ll> count(const string& s) const {
        assert(built && !s.empty() && s[0] == ' ' && s.size() < INT_MAX);
        vector<ll> cnt(tot + 1);
        cnt[0] = 1;
        int u = 0;
        for (int i = 1; i < (int)s.size(); i++) {

            u = step(u, s[i]);
            cnt[u]++;
        }
        for (int i = (int)q.size() - 1; i; i--)
            cnt[fail[q[i]]] += cnt[q[i]];
        return cnt;
    }
};

using AC = DenseAC<>;
// end for string/aho-corasick.cpp
/////////////////////////
// !!!!! Insert every pattern before build(). !!!!
