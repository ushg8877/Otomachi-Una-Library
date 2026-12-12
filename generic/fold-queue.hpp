#pragma once

namespace cp {
// 双栈维护队列从前到后的聚合。Info{} 是单位元，+ 只需满足结合律。
// FoldQueue<std::string> q; q.push("ab"); q.push("c"); q.pop(); assert(q.fold()=="c");
// push、pop 均摊 O(1) 次合并，fold 最多合并一次，另计 Info 自身运算与存储成本。
template <class Info>
class FoldQueue {
    struct Entry {
        Info value;
        Info prefix;
    };

    std::vector<Entry> incoming;
    std::vector<Info> outgoing;

public:
    int size() const { return int(incoming.size() + outgoing.size()); }

    bool empty() const { return incoming.empty() && outgoing.empty(); }

    void push(Info value) {
        Info prefix = incoming.empty() ? value : incoming.back().prefix + value;
        incoming.push_back({std::move(value), std::move(prefix)});
    }

    void pop() {
        assert(!empty());
        if (outgoing.empty()) {
            // 转移时反向入栈。每个栈顶保存从当前队首到两栈分界的有序乘积。
            outgoing.reserve(incoming.size());
            while (!incoming.empty()) {
                auto& value = incoming.back().value;
                if (outgoing.empty())
                    outgoing.push_back(std::move(value));
                else
                    outgoing.push_back(value + outgoing.back());
                incoming.pop_back();
            }
        }
        outgoing.pop_back();
    }

    Info fold() const {
        if (outgoing.empty()) return incoming.empty() ? Info{} : incoming.back().prefix;
        if (incoming.empty()) return outgoing.back();
        return outgoing.back() + incoming.back().prefix;
    }
};
} // namespace cp
