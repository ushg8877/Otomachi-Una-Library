// dbg(a,b,...) 在 LOCAL 下打印行号、表达式和值；提交时参数不求值。
// 支持流可输出的标量、字符串、pair/tuple、嵌套可迭代容器及三种容器适配器。
#ifdef LOCAL
namespace local_debug {
template <class T, class = void>
struct iterable : false_type {};

template <class T>
struct iterable<T, void_t<decltype(std::begin(declval<const T&>())), decltype(std::end(declval<const T&>()))>>
    : true_type {};

template <class T, class = void>
struct tuple_like : false_type {};

template <class T>
struct tuple_like<T, void_t<decltype(tuple_size<T>::value)>> : true_type {};

template <class T>
void print(const T& value);
template <class T, class C>
void print(stack<T, C> a);
template <class T, class C>
void print(queue<T, C> a);
template <class T, class C, class Less>
void print(priority_queue<T, C, Less> a);

template <class... Ts>
void list(const Ts&... xs) {
    size_t i = 0;
    ((std::clog << (i++ ? ", " : ""), print(xs)), ...);
}

template <class T>
void print(const T& value) {
    if constexpr (is_same_v<T, __int128> || is_same_v<T, __uint128_t>) {
        __uint128_t x = value;
        if constexpr (is_same_v<T, __int128>)
            if (value < 0) {
                std::clog << '-';
                x = 0 - x;
            }
        char digits[40], *end = digits + 40, *p = end;
        do {
            *--p = char('0' + x % 10);
            x /= 10;
        } while (x);
        std::clog.write(p, end - p);
    } else if constexpr (is_convertible_v<const T&, string_view>)
        std::clog << quoted(string_view(value));
    else if constexpr (iterable<T>::value) {
        std::clog << '{';
        bool first = true;
        for (const auto& x : value) {
            if (!first) std::clog << ", ";
            first = false;
            print(x);
        }
        std::clog << '}';
    } else if constexpr (tuple_like<T>::value) {
        std::clog << '(';
        apply([](const auto&... xs) { list(xs...); }, value);
        std::clog << ')';
    } else
        std::clog << value;
}

template <class C, class Peek>
void adapter(C& a, Peek peek) {
    std::clog << '[';
    while (!a.empty()) {
        print(peek(a));
        a.pop();
        if (!a.empty()) std::clog << ", ";
    }
    std::clog << ']';
}

template <class T, class C>
void print(stack<T, C> a) {
    adapter(a, [](auto& s) -> decltype(auto) { return s.top(); });
}

template <class T, class C>
void print(queue<T, C> a) {
    adapter(a, [](auto& q) -> decltype(auto) { return q.front(); });
}

template <class T, class C, class Less>
void print(priority_queue<T, C, Less> a) {
    adapter(a, [](auto& q) -> decltype(auto) { return q.top(); });
}

template <class... Ts>
void log(int line, const char* names, const Ts&... xs) {
    std::clog << "[L" << line << "] " << names << " = ";
    list(xs...);
    std::clog << '\n';
}
} // namespace local_debug

#define dbg(...) ::local_debug::log(__LINE__, #__VA_ARGS__, ##__VA_ARGS__)
#else
#define dbg(...) ((void)0)
#endif
