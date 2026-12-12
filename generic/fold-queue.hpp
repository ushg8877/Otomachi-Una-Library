#ifndef OTOMACHI_GENERIC_FOLD_QUEUE_HPP
#define OTOMACHI_GENERIC_FOLD_QUEUE_HPP

namespace cp{
// 双栈维护队列从前到后的聚合。Info{} 是单位元，+ 只需满足结合律。
// FoldQueue<std::string> q; q.push("ab"); q.push("c"); q.pop(); assert(q.fold()=="c");
// push、pop 均摊 O(1) 次合并，fold 最多合并一次，另计 Info 自身运算与存储成本。
template<class Info>
class FoldQueue{
	// 入队栈直到整体倒出前都不会弹栈，只需保留一份总聚合。
	std::vector<Info> incoming;
	std::optional<Info> prefix;
	std::vector<Info> outgoing;

public:
	int size() const{return int(incoming.size()+outgoing.size());}

	bool empty() const{return incoming.empty()&&outgoing.empty();}

	void push(Info value){
		Info next=incoming.empty()?value:*prefix+value;
		incoming.push_back(std::move(value));
		prefix.emplace(std::move(next));
	}

	void pop(){
		assert(!empty());
		if(!outgoing.empty()){
			outgoing.pop_back();
			return;
		}
		// 首元素本次即删除。其余元素倒序转移，保留每个后缀的有序聚合。
		outgoing.reserve(incoming.size()-1);
		while(incoming.size()>1){
			if(outgoing.empty())
				outgoing.push_back(std::move(incoming.back()));
			else
				outgoing.push_back(incoming.back()+outgoing.back());
			incoming.pop_back();
		}
		incoming.pop_back();
		prefix.reset();
	}

	Info fold() const{
		if(outgoing.empty()) return incoming.empty()?Info{}:*prefix;
		if(incoming.empty()) return outgoing.back();
		return outgoing.back()+*prefix;
	}
};
} // 命名空间 cp

#endif
