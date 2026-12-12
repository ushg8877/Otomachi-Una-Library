// 先粘贴 point.cpp、basic.cpp、line.cpp、triangle-center.cpp。半径非负，eps 为长度容差 dx。
struct Circle {
    using P = Point<long double>;
    P o;
    long double r;

    bool contains(P p) const { return dist(p - o) <= r + dx; }

    // 两圆交集面积，包含相离、内含、相切和零半径情形。
    long double overlap_area(const Circle& c) const {
        long double d = dist(c.o - o);
        if (d >= r + c.r) return 0;
        if (d <= abs(r - c.r)) return pi * min(r, c.r) * min(r, c.r);
        auto cap = [&](long double a, long double b) {
            long double cosine = (d * d + (a - b) * (a + b)) / (2 * d * a);
            long double angle = acosl(clamp(cosine, -1.0L, 1.0L));
            return a * a * (angle - sinl(2 * angle) / 2);
        };
        return cap(r, c.r) + cap(c.r, r);
    }

    // 与整条直线相交，返回 0/1/2 个交点。
    vector<P> intersect(const Line& l) const {
        P unit = P(l.v) / l.len, normal(-unit.y, unit.x);
        long double s = l.side(o), d = abs(s);
        if (d > r + dx) return {};
        P foot = o - normal * s;
        if (d >= r - dx) return {foot};
        P off = unit * sqrtl(max(0.0L, (r - d) * (r + d)));
        return {foot - off, foot + off};
    }

    // 重合的正半径圆返回 nullopt，其他情况返回所有交点。
    optional<vector<P>> intersect(const Circle& c) const {
        P v = c.o - o;
        long double d = dist(v);
        if (d <= dx) {
            if (abs(r - c.r) > dx) return vector<P>{};
            if (r == 0 && c.r == 0) return vector<P>{o};
            return nullopt;
        }
        long double sum = r + c.r, diff = r - c.r;
        if (d > sum + dx || d < abs(diff) - dx) return vector<P>{};
        P e = v / d;
        long double t = (d + (diff / d) * sum) / 2;
        P foot = o + e * t;
        if (d >= sum - dx || d <= abs(diff) + dx) return vector<P>{foot};
        long double h = sqrtl(max(0.0L, (r - t) * (r + t)));
        P off(-e.y * h, e.x * h);
        return vector<P>{foot - off, foot + off};
    }

    struct Tangent {
        P a, b, dir;
    }; // 两圆切点与单位方向；切点重合时仍能确定直线。

    // inner=false 求外公切线，inner=true 求内公切线。无穷多条时返回 nullopt。
    optional<vector<Tangent>> tangents(const Circle& c, bool inner = false) const {
        P v = c.o - o;
        long double d = dist(v), r2 = inner ? -c.r : c.r, gap = r - r2;
        if (d <= dx) {
            if (abs(gap) <= dx) return nullopt;
            return vector<Tangent>{};
        }
        if (abs(gap) > d + dx) return vector<Tangent>{};
        P e = v / d, f(-e.y, e.x);
        long double cos_a = clamp(gap / d, -1.0L, 1.0L);
        long double sin_a = sqrtl(max(0.0L, (1 - cos_a) * (1 + cos_a)));
        vector<Tangent> out;
        for (int sign : {-1, 1}) {
            P normal = e * cos_a + f * (sign * sin_a);
            out.push_back({o + normal * r, c.o + normal * r2, {-normal.y, normal.x}});
            if (abs(gap) >= d - dx || (r == 0 && c.r == 0)) break;
        }
        return out;
    }

    // 从 p 引切线。p 在圆内无解，在圆上有一条，圆外有两条。
    optional<vector<Tangent>> tangents(P p) const { return tangents(Circle{p, 0}); }
};

// 随机增量最小覆盖圆，期望 O(n)。空集返回 nullopt，允许重复点与共线点。
template <class T>
optional<Circle>
min_enclosing_circle(const vector<Point<T>>& points,
                     uint64_t seed = chrono::steady_clock::now().time_since_epoch().count()) {
    using P = Circle::P;
    vector<P> p;
    p.reserve(points.size());
    for (const auto& x : points)
        p.emplace_back(x);
    if (p.empty()) return nullopt;
    shuffle(p.begin(), p.end(), mt19937_64(seed));
    auto diameter = [](P a, P b) {
        return Circle{a + (b - a) / 2, dist(b - a) / 2};
    };
    Circle c{p[0], 0};
    for (int i = 1; i < (int)p.size(); ++i)
        if (!c.contains(p[i])) {
            c = {p[i], 0};
            for (int j = 0; j < i; ++j)
                if (!c.contains(p[j])) {
                    c = diameter(p[i], p[j]);
                    for (int k = 0; k < j; ++k)
                        if (!c.contains(p[k])) {
                            if (cross(p[i], p[j], p[k]) != 0) {
                                P o = circumcenter(p[i], p[j], p[k]);
                                c = {o, dist(o - p[i])};
                            } else {
                                // 共线时最远点对给出直径。
                                c = diameter(p[i], p[j]);
                                auto x = diameter(p[i], p[k]), y = diameter(p[j], p[k]);
                                if (x.r > c.r) c = x;
                                if (y.r > c.r) c = y;
                            }
                        }
                }
        }
    return c;
}
