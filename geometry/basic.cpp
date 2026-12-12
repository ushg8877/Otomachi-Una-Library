////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/basic.cpp
//
////////////////////////////////////////////////////////////////
// Floating predicates use dx; comparisons used for sorting stay exact.
const long double pi = acosl(-1), dx = 1e-9;

template <typename T>
int sgn(T x) {
    if constexpr (is_floating_point_v<T>)
        return (x > dx) - (x < -dx);
    else
        return (x > 0) - (x < 0);
}

template <typename T>
bool same(const Point<T>& a, const Point<T>& b) {
    if constexpr (is_floating_point_v<T>)
        return sgn(a.x - b.x) == 0 && sgn(a.y - b.y) == 0;
    else
        return a == b;
}

template <typename T>
int sgn(const Point<T>& p) {
    return p.y < 0 ? -1 : p.y > 0 || p.x < 0 ? 1 : 0;
}

// Strict polar-angle order. Zero vectors must be excluded.
template <typename T>
bool cmp(const Point<T>& a, const Point<T>& b) {
    if (sgn(a) != sgn(b)) return sgn(a) < sgn(b);
    return a * b > 0;
}

template <typename T>
auto cross(const Point<T>& a, const Point<T>& b, const Point<T>& c) {
    using U = typename Point<T>::calc;
    return ((U)b.x - a.x) * ((U)c.y - a.y) - ((U)b.y - a.y) * ((U)c.x - a.x);
}

// 返回极角的稳定排序下标，角度范围 (-pi,pi]。零向量放在最前面。
template <class T>
vector<int> arg_sort(const vector<Point<T>>& points) {
    vector<int> order(points.size());
    iota(order.begin(), order.end(), 0);
    stable_sort(order.begin(), order.end(), [&](int i, int j) {
        const auto &a = points[i], &b = points[j];
        if (a == Point<T>() || b == Point<T>()) return a == Point<T>() && b != Point<T>();
        return cmp(a, b);
    });
    return order;
}

// Twice the unsigned triangle area.
template <typename T>
auto area(const Point<T>& a, const Point<T>& b, const Point<T>& c) {
    auto s = cross(a, b, c);
    return s < 0 ? -s : s;
}

template <typename T>
long double dist(const Point<T>& a) {
    return a.norm();
}

template <typename T>
auto dist2(const Point<T>& a) {
    return a ^ a;
}

// +1: counter-clockwise, -1: clockwise, 0: collinear.
template <typename T>
int dir(const Point<T>& a, const Point<T>& b, const Point<T>& c) {
    return sgn(cross(a, b, c));
}

inline int suf(int x, int n) {
    return x + 1 == n ? 0 : x + 1;
}

inline int pre(int x, int n) {
    return x == 0 ? n - 1 : x - 1;
}

template <typename T>
bool on_segment(const Point<T>& x, const Point<T>& a, const Point<T>& b) {
    using U = typename Point<T>::calc;
    if (dir(a, b, x)) return false;
    return sgn((U)x.x - min(a.x, b.x)) >= 0 && sgn((U)x.x - max(a.x, b.x)) <= 0 &&
           sgn((U)x.y - min(a.y, b.y)) >= 0 && sgn((U)x.y - max(a.y, b.y)) <= 0;
}

template <typename T>
bool strict_intersect(const Point<T>& a, const Point<T>& b, const Point<T>& c, const Point<T>& d) {
    return dir(a, c, d) * dir(b, c, d) == -1 && dir(c, a, b) * dir(d, a, b) == -1;
}

template <typename T>
bool nonstrict_intersect(const Point<T>& a, const Point<T>& b, const Point<T>& c, const Point<T>& d) {
    int ac = dir(a, b, c), ad = dir(a, b, d);
    if (ac * ad > 0) return false;
    int ca = dir(c, d, a), cb = dir(c, d, b);
    if (ca * cb > 0) return false;
    if (ac * ad < 0 && ca * cb < 0) return true;
    return (!ac && on_segment(c, a, b)) || (!ad && on_segment(d, a, b)) || (!ca && on_segment(a, c, d)) ||
           (!cb && on_segment(b, c, d));
}

// Distinct parallel supporting lines, as in the original template.
template <typename T>
bool parallel(const Point<T>& a, const Point<T>& b, const Point<T>& c, const Point<T>& d) {
    using P = Point<typename Point<T>::calc>;
    P u = P(b) - P(a), v = P(d) - P(c);
    assert(u != P() && v != P());
    return !sgn(u * v) && dir(a, b, c) != 0;
}

// Closed rays; a zero direction denotes a single point.
template <typename T>
bool ray_intersect(const Point<T>& a, const Point<T>& b, const Point<T>& c, const Point<T>& d) {
    using P = Point<typename Point<T>::calc>;
    P u = P(b) - P(a), v = P(d) - P(c), w = P(c) - P(a);
    if (same(u, P())) return same(v, P()) ? same(a, c) : (!sgn(w * v) && sgn((-w) ^ v) >= 0);
    if (same(v, P())) return !sgn(w * u) && sgn(w ^ u) >= 0;
    auto s = u * v;
    if (!sgn(s)) return !sgn(w * u) && (sgn(u ^ v) > 0 || sgn(w ^ u) >= 0);
    return sgn(w * v) * sgn(s) >= 0 && sgn(w * u) * sgn(s) >= 0;
}

template <typename T>
bool in_triangle(const Point<T>& p, const Point<T>& a, const Point<T>& b, const Point<T>& c) {
    int s = dir(a, b, c);
    if (!s) return on_segment(p, a, b) || on_segment(p, b, c) || on_segment(p, c, a);
    return dir(a, b, p) * s >= 0 && dir(b, c, p) * s >= 0 && dir(c, a, p) * s >= 0;
}

// end for geometry/basic.cpp
/////////////////////////
// !!!!! Paste point.cpp first. !!!!
