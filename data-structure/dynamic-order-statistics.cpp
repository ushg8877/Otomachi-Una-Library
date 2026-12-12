// 有重复元素的动态整数集合。所有排名从 1 开始，kth(k) 返回第 k 小。
// 随机 Treap，单次期望 O(log d)，d 为不同键数；回收删空的结点。
struct OrderStatistics {
    using Sum = __int128;

private:
    struct Node {
        long long key = 0;
        unsigned long long priority = 0;
        int left = 0, right = 0, count = 0, size = 0;
        Sum sum = 0;
    };

    vector<Node> a{Node{}};
    vector<int> spare;
    int root = 0;
    mt19937_64 rng{(unsigned long long)chrono::steady_clock::now().time_since_epoch().count()};

    void pull(int u) {
        Node& x = a[u];
        x.size = a[x.left].size + x.count + a[x.right].size;
        x.sum = a[x.left].sum + Sum(x.key) * x.count + a[x.right].sum;
    }

    int leaf(long long key) {
        int u;
        if (spare.empty()) {
            u = (int)a.size();
            a.emplace_back();
        } else {
            u = spare.back();
            spare.pop_back();
        }
        a[u] = {key, rng(), 0, 0, 1, 1, key};
        return u;
    }

    int rotate(int u, bool right) {
        int v = right ? a[u].left : a[u].right;
        if (right) {
            a[u].left = a[v].right;
            a[v].right = u;
        } else {
            a[u].right = a[v].left;
            a[v].left = u;
        }
        pull(u);
        pull(v);
        return v;
    }

    int put(int u, long long x) {
        if (!u) return leaf(x);
        if (x == a[u].key)
            ++a[u].count;
        else if (x < a[u].key) {
            int v = put(a[u].left, x);
            a[u].left = v;
            if (a[v].priority > a[u].priority) return rotate(u, true);
        } else {
            int v = put(a[u].right, x);
            a[u].right = v;
            if (a[v].priority > a[u].priority) return rotate(u, false);
        }
        pull(u);
        return u;
    }

    int join(int u, int v) {
        if (!u || !v) return u ? u : v;
        if (a[u].priority > a[v].priority) {
            a[u].right = join(a[u].right, v);
            pull(u);
            return u;
        }
        a[v].left = join(u, a[v].left);
        pull(v);
        return v;
    }

    int remove_one(int u, long long x, bool& found) {
        if (!u) return 0;
        if (x < a[u].key)
            a[u].left = remove_one(a[u].left, x, found);
        else if (x > a[u].key)
            a[u].right = remove_one(a[u].right, x, found);
        else {
            found = true;
            if (--a[u].count == 0) {
                spare.push_back(u);
                return join(a[u].left, a[u].right);
            }
        }
        pull(u);
        return u;
    }

public:
    int size() const { return a[root].size; }

    bool empty() const { return !root; }

    // Strict rank and multiplicity, including at LLONG_MIN / LLONG_MAX.
    int count_less(long long key) const {
        int result = 0;
        for (int u = root; u;) {
            const auto& v = a[u];
            if (key <= v.key)
                u = v.left;
            else {
                result += a[v.left].size + v.count;
                u = v.right;
            }
        }
        return result;
    }

    int count(long long key) const {
        for (int u = root; u;) {
            const auto& v = a[u];
            if (v.key == key) return v.count;
            u = key < v.key ? v.left : v.right;
        }
        return 0;
    }

    Sum sum_bottom_k(int k) const {
        assert(0 <= k && k <= size());
        return a[root].sum - sum_top_k(size() - k);
    }

    void insert(long long x) {
        assert(size() < INT_MAX);
        root = put(root, x);
    }

    bool erase(long long x) {
        bool found = false;
        root = remove_one(root, x, found);
        return found;
    }

    long long kth(int k) const {
        assert(1 <= k && k <= size());
        int u = root;
        for (;;) {
            const Node& x = a[u];
            int small = a[x.left].size;
            if (k <= small)
                u = x.left;
            else if (k <= small + x.count)
                return x.key;
            else {
                k -= small + x.count;
                u = x.right;
            }
        }
    }

    Sum sum_top_k(int k) const {
        assert(0 <= k && k <= size());
        Sum result = 0;
        for (int u = root; k;) {
            const Node& x = a[u];
            if (k <= a[x.right].size) {
                u = x.right;
                continue;
            }
            result += a[x.right].sum;
            k -= a[x.right].size;
            int take = min(k, x.count);
            result += Sum(x.key) * take;
            k -= take;
            u = x.left;
        }
        return result;
    }

    // 非空集合取下中位数。空集合的绝对偏差和定义为 0。
    long long median() const {
        assert(root);
        return kth(size() / 2 + (size() & 1));
    }

    Sum sum_abs(long long x) const {
        int count = 0;
        Sum sum = 0;
        for (int u = root; u;) {
            const Node& v = a[u];
            if (x < v.key)
                u = v.left;
            else {
                count += a[v.left].size + v.count;
                sum += a[v.left].sum + Sum(v.key) * v.count;
                u = v.right;
            }
        }
        return (Sum(x) * count - sum) + (a[root].sum - sum - Sum(x) * (size() - count));
    }

    Sum sum_abs() const { return root ? sum_abs(median()) : 0; }

    Sum dist_to_median() const { return sum_abs(); }
};
