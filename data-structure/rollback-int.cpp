////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/rollback-int.cpp
//
////////////////////////////////////////////////////////////////
template <typename type = int>
struct Rollback {
    vector<pair<type*, type>> buf;

    void set() { buf.clear(); }

    void save(type& x) { buf.emplace_back(&x, x); }

    int version() const {
        assert(buf.size() <= INT_MAX);
        return int(buf.size());
    }

    void roll_back(int t) {
        assert(0 <= t && t <= version());
        while (version() > t) {
            auto& [address, old] = buf.back();
            *address = move(old);
            buf.pop_back();
        }
    }
};

Rollback<int> rollback;

void set() {
    rollback.set();
}

void save(int& x) {
    rollback.save(x);
}

int version() {
    return rollback.version();
}

void roll_back(int t) {
    rollback.roll_back(t);
}

// end for data-structure/rollback-int.cpp
/////////////////////////
// !!!!! Saved elements must keep their addresses until roll_back(). !!!!
// !!!!! Use only one rollback file for the default global functions. !!!!
