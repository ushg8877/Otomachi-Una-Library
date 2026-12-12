////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/point.cpp
//
////////////////////////////////////////////////////////////////
template <typename T = long long>
struct Point {
    using calc = conditional_t<is_integral_v<T>, conditional_t<(sizeof(T) < 8), long long, __int128>, T>;
    T x, y;

    Point(T x = 0, T y = 0) : x(x), y(y) {}

    template <typename U>
    explicit Point(const Point<U>& p) : x(p.x), y(p.y) {}

    friend istream& operator>>(istream& i, Point& p) { return i >> p.x >> p.y; }

    friend ostream& operator<<(ostream& o, const Point& p) { return o << p.x << ' ' << p.y; }

    void output(string s = "") const { cerr << "Point " << s << ": (" << x << "," << y << ")" << endl; }

    long double arg() const { return atan2l((long double)y, (long double)x); }

    calc dot(const Point& b) const { return *this ^ b; }

    calc cross(const Point& b) const { return *this * b; }

    calc norm2() const { return dot(*this); }

    long double norm() const { return hypotl(x, y); }

    Point<long double> rotate(long double angle) const {
        long double c = cosl(angle), s = sinl(angle);
        return {x * c - y * s, x * s + y * c};
    }

    // Exact comparisons, including double; use same(a,b) for epsilon equality.
    friend bool operator==(const Point& a, const Point& b) { return a.x == b.x && a.y == b.y; }

    friend bool operator!=(const Point& a, const Point& b) { return !(a == b); }

    friend bool operator<(const Point& a, const Point& b) { return a.x != b.x ? a.x < b.x : a.y < b.y; }

    Point operator-() const { return {-x, -y}; }

    friend Point operator+(Point a, const Point& b) { return a += b; }

    friend Point operator-(Point a, const Point& b) { return a -= b; }

    friend Point operator*(Point a, T b) { return a *= b; }

    friend Point operator*(T b, Point a) { return a *= b; }

    friend Point operator/(Point a, T b) { return a /= b; }

    Point& operator+=(const Point& b) {
        x += b.x;
        y += b.y;
        return *this;
    }

    Point& operator-=(const Point& b) {
        x -= b.x;
        y -= b.y;
        return *this;
    }

    Point& operator*=(T b) {
        x *= b;
        y *= b;
        return *this;
    }

    Point& operator/=(T b) {
        assert(b != 0);
        x /= b;
        y /= b;
        return *this;
    }

    // Cross product and dot product, respectively.
    friend calc operator*(const Point& a, const Point& b) { return (calc)a.x * b.y - (calc)a.y * b.x; }

    friend calc operator^(const Point& a, const Point& b) { return (calc)a.x * b.x + (calc)a.y * b.y; }
};

// end for geometry/point.cpp
/////////////////////////
// !!!!! Coordinates/scaling must fit T; cross/dot must fit calc. !!!!
