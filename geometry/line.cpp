////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/line.cpp
//
////////////////////////////////////////////////////////////////
// Directed line through a,b; its closed left half-plane is retained.
struct Line {
    Point<double> p, v;
    long double len;
    Line() = default;

    Line(Point<double> a, Point<double> b) : p(a), v(b - a) {
        len = dist(v);
        assert(len > 0 && isfinite(len));
    }

    long double det(const Line& b) const { return (long double)v.x * b.v.y - (long double)v.y * b.v.x; }

    template <typename T>
    long double side(const Point<T>& a) const {
        return ((long double)v.x * ((long double)a.y - p.y) - (long double)v.y * ((long double)a.x - p.x)) /
               len;
    }

    template <typename T>
    bool out(const Point<T>& a) const {
        return side(a) < -dx;
    }

    // 投影与镜像，方向向量不必归一化。
    template <class T>
    Point<long double> project(const Point<T>& a) const {
        using P = Point<long double>;
        P d(v), origin(p);
        return origin + d * (((P(a) - origin) ^ d) / (d ^ d));
    }

    template <class T>
    Point<long double> reflect(const Point<T>& a) const {
        return project(a) * 2 - Point<long double>(a);
    }

    // Internal intersection; directions must not be parallel.
    Point<long double> intersect(const Line& b) const {
        long double s = det(b);
        assert(s != 0);
        Point<long double> u(v), w = Point<long double>(b.p) - Point<long double>(p);
        return Point<long double>(p) + u * ((w * Point<long double>(b.v)) / s);
    }

    friend bool operator<(const Line& a, const Line& b) {
        if (sgn(a.v) != sgn(b.v)) return sgn(a.v) < sgn(b.v);
        return a.det(b) > 0;
    }
};

// Unique intersection; parallel or coincident lines return nullopt.
optional<Point<double>> line_intersection(const Line& a, const Line& b) {
    if (a.det(b) == 0) return nullopt;
    return Point<double>(a.intersect(b));
}

template <typename T>
optional<Point<double>> line_intersection(const Point<T>& a, const Point<T>& b, const Point<T>& c,
                                          const Point<T>& d) {
    assert(a != b && c != d);
    if constexpr (is_floating_point_v<T>) {
        using P = Point<long double>;
        P p(a), q(c);
        P u = P(b) - p, v = P(d) - q;
        assert(u != P() && v != P() && isfinite(u.x) && isfinite(u.y) && isfinite(v.x) && isfinite(v.y));
        auto s = u * v;
        if (!s) return nullopt;
        return Point<double>(p + u * (((q - p) * v) / s));
    } else {
        using P = Point<typename Point<T>::calc>;
        P u = P(b) - P(a), v = P(d) - P(c), w = P(c) - P(a);
        auto s = u * v;
        if (!s) return nullopt;
        long double t = (long double)(w * v) / (long double)s;
        return Point<double>((long double)a.x + (long double)u.x * t,
                             (long double)a.y + (long double)u.y * t);
    }
}

// end for geometry/line.cpp
/////////////////////////
// !!!!! Paste point.cpp, basic.cpp first. !!!!
