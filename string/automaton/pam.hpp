// 已内嵌 string/basic.hpp string/automaton/automaton-node.hpp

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

#ifndef OTOMACHI_STRING_AUTOMATON_AUTOMATON_NODE_HPP
#define OTOMACHI_STRING_AUTOMATON_AUTOMATON_NODE_HPP

// 首次出现的右端点 first_end 随原串下标变化，虚根保留 -1。自动机状态号不变。
namespace cp::seq{
template<class T>
struct AutomatonNode{
	std::map<T,int> next;
	int link=-1,len=0,occ=0,first_end=-1;
};
} // 命名空间 cp::seq

#endif

#ifndef OTOMACHI_STRING_AUTOMATON_PAM_HPP
#define OTOMACHI_STRING_AUTOMATON_PAM_HPP

namespace cp::seq{
// PAM 的 0、1 分别为长度 -1、0 的虚根；真实节点从 2 开始。O(n log |Σ|)。
template<class S>
auto build_pam(const S &s,int base=0){
	assert(base==0||base==1);
	using Node=AutomatonNode<typename S::value_type>;
	std::vector<Node> a(2);
	a.reserve(s.size()+2);
	a[0].len=-1;
	a[0].link=a[1].link=0;
	int last=1;
	for(int i=0;i<int(s.size());++i){
		auto fit=[&](int u){
			while(i-a[u].len-1<0||!(s[i-a[u].len-1]==s[i])) u=a[u].link;
			return u;
		};
		int p=fit(last);
		auto it=a[p].next.find(s[i]);
		if(it!=a[p].next.end())
			last=it->second;
		else{
			int u=a.size();
			a.emplace_back();
			a[u].len=a[p].len+2;
			a[u].first_end=i+base;
			a[u].link=a[u].len==1?1:a[fit(a[p].link)].next.at(s[i]);
			a[p].next[s[i]]=u;
			last=u;
		}
		++a[last].occ;
	}
	for(int u=int(a.size())-1;u>=2;--u) a[a[u].link].occ+=a[u].occ;
	return a;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_pam() const{return seq::build_pam(s,base);}
} // 命名空间 cp

#endif
