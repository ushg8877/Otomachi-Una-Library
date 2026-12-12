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

#ifndef OTOMACHI_STRING_AUTOMATON_SAM_HPP
#define OTOMACHI_STRING_AUTOMATON_SAM_HPP

namespace cp::seq{
template<class S>
auto build_sam(const S &s,int base=0){
	assert(base==0||base==1);
	using Node=AutomatonNode<typename S::value_type>;
	std::vector<Node> a(1);
	a.reserve(2*s.size()+1);
	int last=0;
	for(int i=0;i<int(s.size());++i){
		const auto &c=s[i];
		int u=a.size();
		a.emplace_back();
		a[u].len=a[last].len+1;
		a[u].occ=1;
		a[u].first_end=i+base;
		int p=last;
		int target=-1;
		while(p!=-1){
			auto [it,inserted]=a[p].next.try_emplace(c,u);
			if(!inserted){
				target=it->second;
				break;
			}
			p=a[p].link;
		}
		if(p==-1)
			a[u].link=0;
		else{
			int q=target;
			if(a[q].len==a[p].len+1)
				a[u].link=q;
			else{
				int v=a.size();
				a.push_back(a[q]);
				a[v].len=a[p].len+1;
				a[v].occ=0;
				while(p!=-1){
					auto it=a[p].next.find(c);
					if(it==a[p].next.end()||it->second!=q) break;
					it->second=v;
					p=a[p].link;
				}
				a[q].link=a[u].link=v;
			}
		}
		last=u;
	}
	std::vector<int> cnt(s.size()+1),order(a.size());
	for(auto &v:a) ++cnt[v.len];
	std::partial_sum(cnt.begin(),cnt.end(),cnt.begin());
	for(int u=0;u<int(a.size());++u) order[--cnt[a[u].len]]=u;
	for(int i=int(order.size())-1;i>0;--i){
		int u=order[i];
		a[a[u].link].occ+=a[u].occ;
	}
	return a;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_sam() const{return seq::build_sam(s,base);}
} // 命名空间 cp

#endif
