////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/half-plane.cpp
//
////////////////////////////////////////////////////////////////
// Internal: remove duplicate endpoints, orient CCW, compress degeneracies.
vector<Point<double>> polygon_normalize(vector<Point<double>> a) {
    int n = 0;
    for (auto p : a)
        if (!n || !same(a[n - 1], p)) a[n++] = p;
    if (n > 1 && same(a[0], a[n - 1])) n--;
    a.resize(n);
    long double s = 0;
    for (int i = 1; i + 1 < n; i++)
        s += cross(Point<long double>(a[0]), Point<long double>(a[i]), Point<long double>(a[i + 1]));
    if (s < 0) reverse(a.begin(), a.end());
    if (n > 1 && !sgn(s)) {
        auto [l, r] = minmax_element(a.begin(), a.end());
        if (same(*l, *r)) return {*l};
        return {*l, *r};
    }
    return a;
}

// O(n log n); sorted=true needs polar-sorted directions and takes O(n).
// Bounded result is CCW; point/segment retained. Empty or unbounded -> {}.
vector<Point<double>> half_plane_intersection(vector<Line> a, bool sorted = false) {
    if (!sorted && !is_sorted(a.begin(), a.end())) sort(a.begin(), a.end());
    int n = 0;
    auto same_dir = [](const Line& a, const Line& b) {
        return a.det(b) == 0 && (Point<long double>(a.v) ^ Point<long double>(b.v)) > 0;
    };
    for (auto l : a) {
        assert(l.v != Point<double>());
        if (n && same_dir(a[n - 1], l)) {
            if (a[n - 1].side(l.p) > 0) a[n - 1] = l;
        } else
            a[n++] = l;
    }
    if (n > 1 && same_dir(a[n - 1], a[0])) {
        if (a[0].side(a[n - 1].p) > 0) a[0] = a[n - 1];
        n--;
    }
    if (n < 3) return {};
    // A gap of at least pi cannot enclose a bounded region.
    for (int i = 0; i < n; i++)
        if (a[i].det(a[suf(i, n)]) <= 0) return {};
    // The live queue fits in the already processed prefix of a.
    vector<Point<long double>> p(n);
    int l = 0, r = 0;
    for (int i = 0; i < n; i++) {
        Line x = a[i];
        while (r - l > 1 && x.out(p[r - 2]))
            r--;
        while (r - l > 1 && x.out(p[l]))
            l++;
        if (r > l) {
            if (a[r - 1].det(x) <= 0) return {};
            p[r - 1] = a[r - 1].intersect(x);
        }
        a[r++] = x;
    }
    while (r - l > 2 && a[l].out(p[r - 2]))
        r--;
    while (r - l > 2 && a[r - 1].out(p[l]))
        l++;
    if (r - l < 3 || a[r - 1].det(a[l]) <= 0) return {};
    vector<Point<double>> ans;
    ans.reserve(r - l);
    for (int i = l; i + 1 < r; i++)
        ans.emplace_back(p[i]);
    ans.emplace_back(a[r - 1].intersect(a[l]));
    return polygon_normalize(move(ans));
}

// O(n+m), cyclic convex inputs (CW/CCW), doubles only.
// Returns a CCW polygon, two segment endpoints, one point, or {}.
vector<Point<double>> convex_intersection(vector<Point<double>> a, vector<Point<double>> b) {
    a = polygon_normalize(move(a));
    b = polygon_normalize(move(b));
    if (a.empty() || b.empty()) return {};
    if (a.size() > b.size()) swap(a, b);
    if (b.size() <= 2) {
        vector<Point<double>> c;
        for (auto p : a)
            if (on_segment(p, b[0], b.back())) c.push_back(p);
        for (auto p : b)
            if (on_segment(p, a[0], a.back())) c.push_back(p);
        if (a.size() == 2 && b.size() == 2 && strict_intersect(a[0], a[1], b[0], b[1])) {
            auto p = line_intersection(a[0], a[1], b[0], b[1]);
            if (p) c.push_back(*p);
        }
        return polygon_normalize(convex(move(c)));
    }
    if (a.size() <= 2) {
        Point<double> u = a.back() - a[0];
        long double l = 0, r = 1;
        for (int i = 0; i < (int)b.size(); i++) {
            Line x(b[i], b[suf(i, b.size())]);
            Point<long double> v(x.v), w = Point<long double>(a[0]) - Point<long double>(x.p);
            long double c = (v * w) / x.len, d = (v * Point<long double>(u)) / x.len;
            if (!sgn(d)) {
                if (c < -dx) return {};
                continue;
            }
            if (d > 0)
                l = max(l, -c / d);
            else
                r = min(r, -c / d);
        }
        if (l > r) return {};
        return polygon_normalize({a[0] + u * (double)l, a[0] + u * (double)r});
    }
    auto edges = [](const vector<Point<double>>& a) {
        vector<Line> b;
        b.reserve(a.size());
        for (int i = 0; i < (int)a.size(); i++)
            b.emplace_back(a[i], a[suf(i, a.size())]);
        rotate(b.begin(), min_element(b.begin(), b.end()), b.end());
        return b;
    };
    auto x = edges(a), y = edges(b);
    vector<Line> c;
    c.reserve(x.size() + y.size());
    merge(x.begin(), x.end(), y.begin(), y.end(), back_inserter(c));
    return half_plane_intersection(move(c), true);
}

// end for geometry/half-plane.cpp
/////////////////////////
// !!!!! Paste point.cpp, basic.cpp, convex-hull.cpp, line.cpp first. !!!!
// !!!!! HPI keeps the left side; unbounded results also return {}. !!!!
