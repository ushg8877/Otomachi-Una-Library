// 先粘贴 point.cpp、basic.cpp、line.cpp。Point 的 * 为叉积，^ 为点积。
template <class T = long long>
using Vec = Point<T>;

// 将向量 v 绕原点逆时针旋转 angle 弧度。
template <class T>
Point<long double> rotate_vec(Point<T> v, long double angle) {
    return v.rotate(angle);
}

template <class T = long long>
struct Segment {
    Point<T> a, b;
};

template <class T>
long double distance_to_line(const Point<T>& p, const Line& l) {
    return abs(l.side(p));
}

template <class T>
long double distance_to_segment(Point<T> p, Segment<T> s) {
    using P = Point<long double>;
    P v = P(s.b) - P(s.a), w = P(p) - P(s.a);
    if (s.a == s.b) return dist(w);
    long double t = clamp((w ^ v) / (v ^ v), 0.0L, 1.0L);
    return dist(w - v * t);
}

template <class T>
long double segment_distance(Segment<T> s, Segment<T> t) {
    if (nonstrict_intersect(s.a, s.b, t.a, t.b)) return 0;
    return min({distance_to_segment(s.a, t), distance_to_segment(s.b, t), distance_to_segment(t.a, s),
                distance_to_segment(t.b, s)});
}

// 闭线段交集。空、单点或按字典序排列的重叠段两端点。
template <class T>
vector<Point<double>> segment_intersection(Segment<T> s, Segment<T> t) {
    if (strict_intersect(s.a, s.b, t.a, t.b)) return {*line_intersection(s.a, s.b, t.a, t.b)};
    vector<Point<T>> ends;
    for (auto p : {s.a, s.b, t.a, t.b})
        if (on_segment(p, s.a, s.b) && on_segment(p, t.a, t.b)) ends.push_back(p);
    if (ends.empty()) return {};
    auto [l, r] = minmax_element(ends.begin(), ends.end());
    if (same(*l, *r)) return {Point<double>(*l)};
    return {Point<double>(*l), Point<double>(*r)};
}

// 两端点须在转换为 Point<double> 后仍互异。
template <class T>
Line perpendicular_bisector(Point<T> a, Point<T> b) {
    Point<double> x(a), y(b);
    assert(x != y);
    Point<double> mid = x + (y - x) / 2.0;
    Line result;
    result.p = mid;
    result.v = {x.y - y.y, y.x - x.x};
    result.len = dist(result.v);
    return result;
}

template <class T = long long>
struct Polygon {
    vector<Point<T>> p; // 简单多边形，按边界顺序给出，末尾无需重复首点。

    typename Point<T>::calc signed_area2() const {
        typename Point<T>::calc s = 0;
        for (int i = 1; i + 1 < (int)p.size(); ++i)
            s += cross(p[0], p[i], p[i + 1]);
        return s;
    }

    long double signed_area() const { return (long double)signed_area2() / 2; }

    long double perimeter() const {
        long double s = 0;
        for (int i = 0; i < (int)p.size(); ++i)
            s += dist(Point<long double>(p[i]) - Point<long double>(p[suf(i, p.size())]));
        return s;
    }

    // 严格凸多边形上的 O(log n) 点定位。兼容顺、逆时针，边上返回 0。
    int locate_convex(const Point<T>& q) const {
        const int n = int(p.size());
        if (n <= 2) return locate(q);
        const int sign = dir(p[0], p[1], p.back());
        assert(sign != 0);
        auto side = [&](int i) {
            return sign * dir(p[0], p[i], q);
        };
        if (!side(1)) return on_segment(q, p[0], p[1]) ? 0 : -1;
        if (!side(n - 1)) return on_segment(q, p[0], p.back()) ? 0 : -1;
        if (side(1) < 0 || side(n - 1) > 0) return -1;
        int l = 1, r = n - 1;
        while (l + 1 < r) {
            int mid = l + (r - l) / 2;
            if (side(mid) >= 0)
                l = mid;
            else
                r = mid;
        }
        return sign * dir(p[l], p[r], q);
    }

    // 任意简单多边形，外部 -1、边界 0、内部 1，O(n)。
    int locate(Point<T> q) const {
        bool inside = false;
        for (int i = 0; i < (int)p.size(); ++i) {
            const auto &a = p[i], &b = p[suf(i, p.size())];
            if (on_segment(q, a, b)) return 0;
            if ((a.y > q.y) != (b.y > q.y) && (dir(a, b, q) > 0) == (b.y > a.y)) inside = !inside;
        }
        return inside ? 1 : -1;
    }
};
