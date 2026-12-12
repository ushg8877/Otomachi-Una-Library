// 先粘贴 point.cpp、basic.cpp。输入须是严格凸包，可直接传 convex(points) 的结果。
// 两个卡壳函数均为 O(h)，支持顺时针、逆时针以及不超过两个点的凸包。
template <class T>
pair<int, int> hull_diameter(const vector<Point<T>>& h) {
    int n = (int)h.size();
    if (n < 2) return {n - 1, n - 1};
    pair<int, int> ans{0, 1};
    using Wide = typename Point<T>::calc;
    auto sq = [&](int u, int v) {
        return dist2(Point<Wide>(h[u]) - Point<Wide>(h[v]));
    };
    auto best = sq(0, 1);
    auto relax = [&](int u, int v) {
        auto d = sq(u, v);
        if (d > best) best = d, ans = {u, v};
    };
    int k = 1;
    for (int i = 0; i < n && n > 2; ++i) {
        int j = suf(i, n);
        auto height = [&](int v) {
            return area(h[i], h[j], h[v]);
        };
        auto current = height(k), next = height(suf(k, n));
        while (next > current) {
            k = suf(k, n);
            current = next;
            next = height(suf(k, n));
        }
        relax(i, k);
        relax(j, k);
        if (next == current) {
            relax(i, suf(k, n));
            relax(j, suf(k, n));
        }
    }
    return ans;
}

struct BoundingRectangle {
    long double area;
    array<Point<long double>, 4> corners; // 沿矩形边界排列
};

// 最小面积外接矩形，空集返回 nullopt，点或线段的面积为零。
template <class T>
optional<BoundingRectangle> min_area_rectangle(const vector<Point<T>>& h) {
    using P = Point<long double>;
    int n = (int)h.size();
    if (!n) return nullopt;
    if (n <= 2) return BoundingRectangle{0, {P(h.front()), P(h.back()), P(h.back()), P(h.front())}};
    int orientation = cross(h[0], h[1], h[2]) > 0 ? 1 : -1;
    int right = 0, left = 0, top = 0;
    BoundingRectangle best{numeric_limits<long double>::infinity(), {}};
    for (int i = 0; i < n; ++i) {
        P origin(h[i]), e = P(h[suf(i, n)]) - origin;
        e /= dist(e);
        P f(-e.y * orientation, e.x * orientation);
        auto support = [&](int& idx, P axis) {
            auto delta = [&](int a, int b) {
                return (P(h[b]) - P(h[a])) ^ axis;
            };
            if (!i)
                for (int k = 1; k < n; ++k)
                    if (delta(idx, k) > 0) idx = k;
            // 平行于边时取最后一个极点，保证下一条边仍可单向移动。
            for (int steps = 0; steps + 1 < n && delta(idx, suf(idx, n)) >= 0; ++steps)
                idx = suf(idx, n);
        };
        support(right, e);
        support(left, -e);
        support(top, f);
        long double lo = (P(h[left]) - origin) ^ e, hi = (P(h[right]) - origin) ^ e;
        long double height = (P(h[top]) - origin) ^ f, a = (hi - lo) * height;
        if (a < best.area) {
            P p = origin + e * lo, q = origin + e * hi;
            best = {a, {p, q, q + f * height, p + f * height}};
        }
    }
    return best;
}
