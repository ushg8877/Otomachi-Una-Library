////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/rollback-int64.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = int, typename type1 = ll>
struct Rollback2 {
    static_assert(!is_same_v<type, type1>);
    vector<pair<type*, type>> buf;
    vector<pair<type1*, type1>> buf1;
    int saved_ele = 0;
    vector<char> R = vector<char>(1);

    void set() {
        saved_ele = 0;
        buf.clear();
        buf1.clear();
        R.assign(1, false);
    }

    // Both buffers share a single version counter.
    void save(type& x) {
        assert(saved_ele < INT_MAX);
        buf.emplace_back(&x, x);
        R.push_back(false);
        ++saved_ele;
    }

    void save(type1& x) {
        assert(saved_ele < INT_MAX);
        buf1.emplace_back(&x, x);
        R.push_back(true);
        ++saved_ele;
    }

    int version() const { return saved_ele; }

    void roll_back(int t) {
        assert(0 <= t && t <= version());
        while (saved_ele > t) {
            if (R[saved_ele]) {
                auto& [address, old] = buf1.back();
                *address = move(old);
                buf1.pop_back();
            } else {
                auto& [address, old] = buf.back();
                *address = move(old);
                buf.pop_back();
            }
            saved_ele--;
            R.pop_back();
        }
    }
};

Rollback2<int, ll> rollback;

void set() {
    rollback.set();
}

void save(int& x) {
    rollback.save(x);
}

void save(ll& x) {
    rollback.save(x);
}

int version() {
    return rollback.version();
}

void roll_back(int t) {
    rollback.roll_back(t);
}

// end for data-structure/rollback-int64.cpp
/////////////////////////
// !!!!! Saved elements must keep their addresses until roll_back(). !!!!
// !!!!! Use only one rollback file for the default global functions. !!!!
