////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/deque.cpp
//
////////////////////////////////////////////////////////////////
template <typename T>
struct Deque {
private:
    vector<T> a;
    int l = 0, n = 0;

    int id(int i) const {
        size_t p = (size_t)l + i;
        return p < a.size() ? p : p - a.size();
    }

    void rebuild(int m) {
        vector<T> b(m);
        int k = min(n, capacity() - l);
        move(a.begin() + l, a.begin() + l + k, b.begin());
        move(a.begin(), a.begin() + n - k, b.begin() + k);
        a.swap(b);
        l = 0;
    }

    void grow() {
        if (n < capacity()) return;
        assert(n < INT_MAX);
        reserve((int)min(1ll * n + n / 2 + 1, (long long)INT_MAX));
    }

    void erase(int i) {
        if constexpr (!is_trivially_destructible_v<T>) {
            T x{};
            std::swap(a[i], x);
        }
    }

public:
    Deque() = default;

    // An empty queue with m reserved slots, not m elements.
    explicit Deque(int m) { set(m); }

    Deque(const Deque&) = default;

    Deque(Deque&& b) noexcept : a(move(b.a)), l(b.l), n(b.n) { b.l = b.n = 0; }

    Deque& operator=(Deque b) noexcept {
        swap(b);
        return *this;
    }

    void swap(Deque& b) noexcept {
        a.swap(b.a);
        std::swap(l, b.l);
        std::swap(n, b.n);
    }

    // Clear all elements and reserve exactly m slots; set() releases storage.
    void set(int m = 0) {
        assert(m >= 0);
        if constexpr (is_trivial_v<T>) {
            if (m == capacity()) {
                l = n = 0;
                return;
            }
        }
        vector<T>(m).swap(a);
        l = n = 0;
    }

    int size() const { return n; }

    int capacity() const { return a.size(); }

    bool empty() const { return n == 0; }

    // Keep elements; grow to m slots if necessary. O(m).
    void reserve(int m) {
        assert(m >= 0);
        if (m > capacity()) rebuild(m);
    }

    // Reclaim unused slots, keeping the order. O(old capacity) for general T.
    void shrink() {
        if (n < capacity()) rebuild(n);
    }

    // Keep the allocation. Trivial elements need no per-element destruction.
    void clear() {
        if constexpr (!is_trivially_destructible_v<T>)
            while (n)
                pop_back();
        l = n = 0;
    }

    // 0-based random access, O(1).
    decltype(auto) operator[](int i) {
        assert(0 <= i && i < n);
        return a[id(i)];
    }

    decltype(auto) operator[](int i) const {
        assert(0 <= i && i < n);
        return a[id(i)];
    }

    decltype(auto) front() { return (*this)[0]; }

    decltype(auto) front() const { return (*this)[0]; }

    decltype(auto) back() { return (*this)[n - 1]; }

    decltype(auto) back() const { return (*this)[n - 1]; }

    // Amortized O(1); passing by value also permits q.push_back(q.front()).
    void push_back(T x) {
        grow();
        a[id(n)] = move(x);
        n++;
    }

    template <class... Args>
    decltype(auto) emplace_back(Args&&... args) {
        push_back(T(std::forward<Args>(args)...));
        return back();
    }

    template <class... Args>
    decltype(auto) emplace_front(Args&&... args) {
        push_front(T(std::forward<Args>(args)...));
        return front();
    }

    void push_front(T x) {
        grow();
        int p = l ? l - 1 : capacity() - 1;
        a[p] = move(x);
        l = p;
        n++;
    }

    // O(1); releases the removed value's resources, keeping buffer capacity.
    void pop_front() {
        assert(n);
        erase(l);
        if (++l == capacity()) l = 0;
        if (!--n) l = 0;
    }

    void pop_back() {
        assert(n);
        erase(id(n - 1));
        if (!--n) l = 0;
    }

    // Copy elements in logical order, O(size()); requires copyable T.
    vector<T> to_vector() const {
        vector<T> b;
        b.reserve(n);
        int k = min(n, capacity() - l);
        b.insert(b.end(), a.begin() + l, a.begin() + l + k);
        b.insert(b.end(), a.begin(), a.begin() + n - k);
        return b;
    }
};

// end for data-structure/deque.cpp
/////////////////////////
// !!!!! T must support default construction and move operations. !!!!
// !!!!! Reallocation invalidates references; pop does not shrink capacity. !!!!
