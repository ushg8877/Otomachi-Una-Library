// 已内嵌 string/basic.hpp

#ifndef OTOMACHI_STRING_BASIC_HPP
#define OTOMACHI_STRING_BASIC_HPP

// cp::String s("ababa",1); auto p=s.kmp_find("aba"); 返回 {1,3}。默认从 0 开始。
// 不加占位符。s[i] 使用指定的起始下标，底层字符串与返回的长度表始终紧凑存放。
// 每组接口上方标明实现文件。复制对应文件即可，已经贴过的部分会自动跳过。
namespace cp{
struct String{
	std::string s;
	int base=0;

	String()=default;
	explicit String(std::string str,int first=0):s(std::move(str)),base(first){
		assert(first==0||first==1);
	}
	int size() const{return int(s.size());}
	bool empty() const{return s.empty();}
	char &operator[](int i){return s[i-base];}
	char operator[](int i) const{return s[i-base];}
	void read(std::istream &in=std::cin){in>>s;}
	void print(std::ostream &out=std::cout) const{out<<s<<'\n';}
	bool is_palindrome() const{return std::equal(s.begin(),s.begin()+size()/2,s.rbegin());}

	// 扩展 string/kmp.hpp
	auto min_period() const;
	auto kmp_pi() const;
	auto kmp_find(std::string_view pattern) const;
	auto z_func() const;

	// 扩展 string/manacher.hpp
	auto manacher() const;

	// 扩展 string/hash.hpp
	auto rolling_hash() const;

	// 扩展 string/suffix.hpp
	auto suffix_array() const;

	// 扩展 string/lyndon.hpp
	auto min_rotation() const;
	auto lyndon_factorization() const;

	// 扩展 string/automaton/sam.hpp
	auto build_sam() const;

	// 扩展 string/automaton/pam.hpp
	auto build_pam() const;

	// 扩展 string/automaton/ac.hpp
	static auto build_ac_automaton(const std::vector<std::string> &patterns);
	// 扩展结束
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_AUTOMATON_AC_HPP
#define OTOMACHI_STRING_AUTOMATON_AC_HPP

namespace cp::seq{
template<class T>
struct ACAutomaton{
	struct Node{
		std::map<T,int> next;
		int fail=0;
	};

	std::vector<Node> a{1};
	std::vector<int> order{0},terminal;

	int step(int u,const T &c) const{
		while(true){
			auto it=a[u].next.find(c);
			if(it!=a[u].next.end()) return it->second;
			if(!u) return 0;
			u=a[u].fail;
		}
	}

	// 按模式输入顺序给出现次数；可重叠，重复模式分别计数，空模式出现 n+1 次。
	template<class S>
	std::vector<int> count(const S &text) const{
		std::vector<int> freq(a.size()),out;
		out.reserve(terminal.size());
		int u=0;
		freq[0]=1;
		for(const auto &c:text){
			u=step(u,c);
			++freq[u];
		}
		for(int i=int(order.size())-1;i>0;--i) freq[a[order[i]].fail]+=freq[order[i]];
		for(int v:terminal) out.push_back(freq[v]);
		return out;
	}
};

template<class Patterns>
auto build_ac(const Patterns &patterns){
	using T=typename Patterns::value_type::value_type;
	ACAutomaton<T> ac;
	for(const auto &pat:patterns){
		int u=0;
		for(const auto &c:pat){
			auto [it,inserted]=ac.a[u].next.try_emplace(c,int(ac.a.size()));
			u=it->second;
			if(inserted) ac.a.emplace_back();
		}
		ac.terminal.push_back(u);
	}
	ac.order.reserve(ac.a.size());
	for(std::size_t i=0;i<ac.order.size();++i){
		int u=ac.order[i];
		for(const auto &e:ac.a[u].next){
			int v=e.second;
			ac.a[v].fail=u?ac.step(ac.a[u].fail,e.first):0;
			ac.order.push_back(v);
		}
	}
	return ac;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_ac_automaton(const std::vector<std::string> &patterns){return seq::build_ac(patterns);}
} // 命名空间 cp

#endif
