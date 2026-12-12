#pragma once
// cp::String s("ababa"); auto p=s.kmp_find("aba"); 返回 {0,2}。位置从 0 编号。
// 每组接口上方标明实现文件。可直接包含该文件，或将其中的定义粘在本结构体后。
namespace cp{
struct String{
	std::string s;

	String()=default;
	explicit String(std::string str):s(std::move(str)){}
	int size() const{return int(s.size());}
	bool empty() const{return s.empty();}
	char &operator[](int i){return s[i];}
	char operator[](int i) const{return s[i];}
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
