// 平面最近点对。先粘贴 geometry/point.cpp。O(n log n) 时间，O(n) 额外空间。
// 返回原数组中的两个下标，少于两个点时返回 {-1,-1}。平方距离应能用 Point<T>::calc 表示。
// vector<Point<int>> p{{0,0},{5,1},{4,1}}; auto [i,j]=closest_pair(p);
template <class T>
pair<int, int> closest_pair(const vector<Point<T>>& points) {
    using Wide = typename Point<T>::calc;
    const int n = int(points.size());
    if (n < 2) return {-1, -1};
    vector<int> order(n), buffer(n);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int i, int j) { return points[i] < points[j]; });
    auto square = [](Wide x) {
        return x * x;
    };
    auto distance2 = [&](int i, int j) {
        return square(Wide(points[i].x) - points[j].x) + square(Wide(points[i].y) - points[j].y);
    };
    pair<int, int> answer{order[0], order[1]};
    Wide best = distance2(order[0], order[1]);
    auto by_y = [&](int i, int j) {
        return points[i].y < points[j].y;
    };
    // 进入时按 x 有序，返回时按 y 有序。归并缓冲区随后复用为中间条带。
    auto solve = [&](auto&& self, int l, int r) -> void {
        if (r - l <= 1 || best == 0) return;
        int mid = l + (r - l) / 2;
        Wide cut = points[order[mid]].x;
        self(self, l, mid);
        self(self, mid, r);
        if (best == 0) return;
        merge(order.begin() + l, order.begin() + mid, order.begin() + mid, order.begin() + r,
              buffer.begin() + l, by_y);
        copy(buffer.begin() + l, buffer.begin() + r, order.begin() + l);
        int count = 0;
        for (int k = l; k < r; ++k) {
            int i = order[k];
            if (square(Wide(points[i].x) - cut) >= best) continue;
            for (int t = count - 1; t >= 0; --t) {
                int j = buffer[t];
                if (square(Wide(points[i].y) - points[j].y) >= best) break;
                Wide d = distance2(i, j);
                if (d < best) {
                    best = d;
                    answer = {i, j};
                }
            }
            buffer[count++] = i;
        }
    };
    solve(solve, 0, n);
    return answer;
}
