////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/priority-queue-two-stacks.cpp
//
////////////////////////////////////////////////////////////////
// 用可撤销栈维护带优先级的操作。push(x,w) 插入，pop() 删除当前最大权值，返回需撤销的步数。
// 查询前将 prep() 返回的操作按顺序压栈。等权可以删除任意一项。
template <typename T>
struct pq2stack {
private:
    struct info {
        T value;
        int priority;
        bool marked;

        inline bool operator<(const info& x) const { return priority < x.priority; }
    };

    int sorted_end = 0, marked = 0, applied = 0;
    vector<info> items, scratch;

public:
    void set() {
        sorted_end = marked = applied = 0;
        items.clear();
        scratch.clear();
    }

    vector<T> prep() {
        vector<T> result;
        result.reserve(items.size() - applied);
        while (applied < int(items.size()))
            result.push_back(items[applied++].value);
        return result;
    }

    void push(T x, int priority) { items.push_back({move(x), priority, false}); }

    void imerge(int i, int j, int k) {
        if (i == j || j == k) return;
        scratch.clear();
        scratch.reserve(k - i);
        auto it = [&](int p) {
            return make_move_iterator(items.begin() + p);
        };
        std::merge(it(i), it(j), it(j), it(k), back_inserter(scratch));
        std::move(scratch.begin(), scratch.end(), items.begin() + i);
    }

    int pop() {
        // 保留不参与本轮归并的操作前缀。每轮处理末尾 lowbit(marked) 个标记。
        assert(!items.empty());
        int remaining = (marked ? marked & -marked : inf<int>), minimum = items.size() - 1,
            rebuild_from = minimum;
        for (int i = items.size() - 1; i >= 0; i--) {
            if (items[i].marked) {
                items[i].marked = false;
                remaining--;
            }
            if (items[i] < items[minimum])
                minimum = i;
            else
                rebuild_from = i;
            if (remaining == 0) break;
        }
        // 上次 pop 后追加的操作尚未排序，先单独排序，再与旧的有序段归并。
        sort(items.begin() + sorted_end, items.end());
        int cut = items.size();
        for (int i = items.size() - 1; i > rebuild_from; i--)
            if (items[i] < items[i - 1]) {
                imerge(i, cut, items.size());
                cut = i;
            }
        imerge(rebuild_from, cut, items.size());
        // 已压入外部栈且位于重排区间的操作，调用方必须先撤销。
        int result = max(0, applied - rebuild_from);
        int maximum = (int)items.size() - 1;
        for (int i = sorted_end; i < (int)items.size(); i++)
            if (items[i].priority > items[maximum].priority) maximum = i;
        if (maximum != (int)items.size() - 1) swap(items[maximum], items.back());
        items.pop_back();
        chkmin(applied, rebuild_from);
        sorted_end = items.size();
        if (marked == 0) {
            for (int i = 0; i < sorted_end; i++)
                items[i].marked = true;
            marked = sorted_end;
        } else {
            for (int i = sorted_end - (marked & -marked) + 1; i < sorted_end; i++)
                items[i].marked = true;
            marked--;
        }
        return result;
    }
};

// end for data-structure/priority-queue-two-stacks.cpp
/////////////////////////
// !!!!! Requires chkmin; call prep() before each query. !!!!
