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

#ifndef OTOMACHI_STRING_MANACHER_HPP
#define OTOMACHI_STRING_MANACHER_HPP

namespace cp::seq{
struct Radii{
	std::vector<int> odd,even;
};

// 只存半径。原串位置 i 的奇、偶半径分别在 odd[i-base]、even[i-base]。
// 半径 k 对应的奇、偶区间分别为 [i-k+1,i+k-1]、[i-k,i+k-1]。O(n)。
template<class S>
Radii manacher(const S &s){
	const int n=s.size();
	Radii d{std::vector<int>(n),std::vector<int>(n)};
	for(int parity=0;parity<=1;++parity){
		auto &a=parity?d.even:d.odd;
		for(int i=0,l=0,r=-1;i<n;++i){
			int k=i>r?1-parity:std::min(a[l+(r-i)+parity],r-i+1);
			while(i-k-parity>=0&&i+k<n&&s[i-k-parity]==s[i+k]) ++k;
			a[i]=k;
			if(i+k-1>r){
				l=i-k+1-parity;
				r=i+k-1;
			}
		}
	}
	return d;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::manacher() const{return seq::manacher(s);}
} // 命名空间 cp

#endif
