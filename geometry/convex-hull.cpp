////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/convex-hull.cpp
//
////////////////////////////////////////////////////////////////
// Twice the unsigned convex-polygon area; either cyclic orientation.
template <typename T>
auto convec_area(const vector<Point<T>>& a) {
    typename Point<T>::calc s = 0;
    for (int i = 1; i + 1 < (int)a.size(); i++)
        s += cross(a[0], a[i], a[i + 1]);
    return s < 0 ? -s : s;
}

// Clockwise hull, no repeated endpoint or collinear middle points.
template <typename T>
vector<Point<T>> convex(vector<Point<T>> a) {
    if (!is_sorted(a.begin(), a.end())) sort(a.begin(), a.end());
    a.erase(unique(a.begin(), a.end()), a.end());
    if (a.size() <= 2) return a;
    vector<Point<T>> b;
    b.reserve(a.size() + 1);
    int s = 0, t = 0;
    int n = a.size();
    for (int k = 0; k < 2; k++, s = t) {
        for (int i = 0; i < n; i++) {
            const auto& p = a[k ? n - 1 - i : i];
            while (t >= s + 2 && dir(b[t - 2], b[t - 1], p) >= 0)
                t--, b.pop_back();
            b.push_back(p);
            t++;
        }
        b.pop_back();
        t--;
    }
    return b;
}

// 默认返回逆时针凸包。旧接口 convex(a) 仍为顺时针。共线时只保留两端点。
template <class T>
vector<Point<T>> convex_hull(vector<Point<T>> a, bool clockwise = false) {
    auto h = convex(move(a));
    if (!clockwise && h.size() > 2) reverse(h.begin() + 1, h.end());
    return h;
}

// end for geometry/convex-hull.cpp
/////////////////////////
// !!!!! Paste point.cpp, basic.cpp first. !!!!
