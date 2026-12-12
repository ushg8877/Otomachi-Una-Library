////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/ordered-disjoint-interval-tree.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = int>
struct seg {
    int l, r;
    type c;

    seg() : l(0), r(0), c() {}

    seg(int _l, int _r, const type& _c = type()) : l(_l), r(_r), c(_c) {}

    inline bool operator<(const seg& x) const { return l < x.l; }
};

template <typename type = int>
struct ODT {
    using node = seg<type>;

private:
    std::set<node> intervals;
    long long covered = 0;

    auto cut(int y) {
        auto it = intervals.lower_bound(node(y, 0));
        if (it == intervals.begin() || (it != intervals.end() && it->l == y)) return it;
        auto left = prev(it);
        if (left->r < y) return it;
        auto part = intervals.extract(left);
        node right(y, part.value().r, part.value().c);
        part.value().r = y - 1;
        intervals.insert(it, move(part));
        return intervals.insert(it, move(right));
    }

public:
    void set() {
        intervals.clear();
        covered = 0;
    }

    // Integer closed intervals; gaps are allowed. Splitting a gap returns the next interval.
    auto split(int x) { return cut(x); }

    std::optional<type> get(int x) const {
        auto it = intervals.upper_bound(node(x, 0));
        if (it == intervals.begin() || std::prev(it)->r < x) return std::nullopt;
        return std::prev(it)->c;
    }

    // Number of covered integer coordinates. All stored colors, including zero, count.
    long long union_length() const { return covered; }

    vector<node> erase(int l, int r) {
        // 在 r+1 和 l 处分裂，使后续删除的每个区间都完整落在 [l,r] 内。
        assert(l <= r);
        if (r < INT_MAX) cut(r + 1);
        auto it = cut(l);
        vector<node> pieces;
        while (it != intervals.end() && it->l <= r) {
            pieces.push_back(*it);
            covered -= (long long)it->r - it->l + 1;
            it = intervals.erase(it);
        }
        return pieces;
    }

    // Read without splitting; repeated queries never fragment the stored intervals.
    template <class Visit>
    void visit(int l, int r, Visit&& f) const {
        assert(l <= r);
        auto it = intervals.lower_bound(node(l, 0));
        if (it != intervals.begin() && prev(it)->r >= l) --it;
        for (; it != intervals.end() && it->l <= r; ++it)
            f(max(l, it->l), min(r, it->r), it->c);
    }

    vector<node> extract(int l, int r) const {
        vector<node> result;
        visit(l, r, [&](int a, int b, const type& c) { result.emplace_back(a, b, c); });
        return result;
    }

    void add(int l, int r, const type& c) {
        assert(l <= r);
        if (intervals.insert(node(l, r, c)).second) covered += (long long)r - l + 1;
    }

    // Overwrite [l,r]; return the old covered pieces clipped to that range.
    vector<node> assign(int l, int r, const type& c) {
        auto old = erase(l, r);
        add(l, r, c);
        return old;
    }
};

// end for data-structure/ordered-disjoint-interval-tree.cpp
/////////////////////////
// !!!!! Erase the target range before adding a new segment. !!!!
