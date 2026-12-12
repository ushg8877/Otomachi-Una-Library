// 已内嵌 sequence/basic.hpp string/all.hpp

#ifndef OTOMACHI_SEQUENCE_BASIC_HPP
#define OTOMACHI_SEQUENCE_BASIC_HPP

// GNU C++17。粘贴在 basic/template.cpp 的 main 前，标准库头文件由底稿提供。
// 统计和滑窗可用 sequence/stats-window.hpp，所有扩展见 sequence/all.hpp。
// cp::Sequence<int> a{3,1,2}; auto pref=a.prefix_sum(); a.sort(); a.print();
// cp::Sequence<int> zeros(3);         // 三个 0
// cp::Sequence<int> single{3};        // 一个 3
// auto seq=cp::Sequence<long long>::read(n);

namespace cp::seq{
// 32 位整数提升为 long long；64 位整数提升为 __int128。也可以显式指定累加类型。
template<class T>
using Accum=std::conditional_t<std::is_integral_v<T>,std::conditional_t<(sizeof(T)<=4),long long,__int128>,T>;

// Compare 只要求严格弱序，判重和分配秩都使用该顺序定义的等价类。
namespace sort_detail{
// 大整数数组按字节稳定排序。最高字节翻转符号位，负数排在非负数前。
template<class T,class Compare>
constexpr bool radix_key=std::is_integral_v<T>&&!std::is_same_v<T,bool>&&sizeof(T)<=8 &&
                           (std::is_same_v<Compare,std::less<>>||std::is_same_v<Compare,std::less<T>>);

template<class T,class Item,class Key>
void radix(std::vector<Item> &a,Key key){
	using U=std::make_unsigned_t<T>;
	constexpr int bytes=sizeof(T);
	auto digit=[&](const Item &x,int i){
		unsigned d=(U(key(x))>>(8*i))&255;
		return std::is_signed_v<T>&&i==bytes-1?d^128:d;
	};
	// 一次统计所有桶。整列相同的字节不搬运，常见的小值域只需一两轮。
	int count[bytes][256]{};
	for(const auto &x:a)
		for(int i=0;i<bytes;++i) ++count[i][digit(x,i)];
	std::vector<Item> tmp(a.size());
	Item *src=a.data(), *dst=tmp.data();
	for(int i=0;i<bytes;++i){
		if(count[i][digit(src[0],i)]==int(a.size())) continue;
		int pos=0;
		for(auto &c:count[i]){
			int len=c;
			c=pos;
			pos+=len;
		}
		for(std::size_t j=0;j<a.size();++j) dst[count[i][digit(src[j],i)]++]=src[j];
		std::swap(src,dst);
	}
	// 保留原数组的容量和已有引用。
	if(src!=a.data()) std::copy_n(src,a.size(),a.data());
}

template<class T,class Compare>
void sort_values(std::vector<T> &a,Compare comp){
	if(std::is_sorted(a.begin(),a.end(),comp)) return;
	if constexpr(radix_key<T,Compare>){
		if(a.size()>=1024&&a.size()<=INT_MAX) return radix<T>(a,[](T x){return x;});
	}
	std::sort(a.begin(),a.end(),comp);
}
} // 命名空间 sort_detail

template<class T,class Compare=std::less<>>
std::vector<T> unique_sorted(std::vector<T> a,Compare comp={}){
	sort_detail::sort_values(a,comp);
	auto same=[&](const auto &x,const auto &y){
		return !comp(x,y)&&!comp(y,x);
	};
	a.erase(std::unique(a.begin(),a.end(),same),a.end());
	return a;
}

template<class T,class Compare=std::less<>>
std::vector<int> arg_sort(const std::vector<T> &a,Compare comp={}){
	std::vector<int> p(a.size());
	std::iota(p.begin(),p.end(),0);
	auto before=[&](int i,int j){
		return comp(a[i],a[j]);
	};
	if(std::is_sorted(p.begin(),p.end(),before)) return p;
	if constexpr(sort_detail::radix_key<T,Compare>){
		if(a.size()>=1024){
			sort_detail::radix<T>(p,[&](int i){return a[i];});
			return p;
		}
	}
	std::stable_sort(p.begin(),p.end(),before);
	return p;
}

// 对下标只排序一次，顺扫回填秩。字典保留每组的第一个原值。
template<class T,class Compare=std::less<>>
auto compress(const std::vector<T> &a,Compare comp={}){
	auto order=arg_sort(a,comp);
	std::vector<T> dict;
	std::vector<int> ranks(a.size());
	for(int i:order){
		if(dict.empty()||comp(dict.back(),a[i])) dict.push_back(a[i]);
		ranks[i]=int(dict.size())-1;
	}
	return std::make_pair(std::move(ranks),std::move(dict));
}

template<class T>
auto run_length_encode(const std::vector<T> &a){
	std::vector<std::pair<T,int>> runs;
	for(const auto &x:a){
		if(!runs.empty()&&runs.back().first==x)
			++runs.back().second;
		else
			runs.emplace_back(x,1);
	}
	return runs;
}

// 将值域 off..off+n-1 的排列转为内部 0..n-1；出现重复或越界值返回空 optional。
template<class T>
std::optional<std::vector<int>> normalize_perm(const std::vector<T> &a,int off){
	static_assert(std::is_integral_v<T>,"permutation labels must be integral");
	if(!a.empty()&&static_cast<__int128>(off)+a.size()-1>std::numeric_limits<int>::max())
		throw std::out_of_range("permutation labels must fit int");
	std::vector<int> p;
	p.reserve(a.size());
	std::vector<char> seen(a.size());
	for(auto v:a){
		__int128 x=static_cast<__int128>(v)-off;
		if(x<0||x>=static_cast<__int128>(a.size())||seen[static_cast<int>(x)]) return std::nullopt;
		int i=static_cast<int>(x);
		seen[i]=true;
		p.push_back(i);
	}
	return p;
}
} // 命名空间 cp::seq

namespace cp{
// cp::Sequence<int,1> a{3,1,2}; a[1] 是 3。原数组和返回的向量均紧凑存放。
// 位置、置换标签、离散化的秩从 Base 开始。长度、前缀项数和幂次仍从 0 计算。
template<class T,int Base=0>
struct Sequence{
	static_assert(Base==0||Base==1);
	static constexpr int base=Base;

private:
	static void shift_positions(std::vector<int> &pos){
		if constexpr(Base)
			for(int &i:pos)
				if(i>=0) ++i;
	}

	static std::size_t checked_size(int n){
		if(n<0) throw std::invalid_argument("negative sequence size");
		return static_cast<std::size_t>(n);
	}

public:
	// 始终按 0..size()-1 存放；所有查询均读取当前内容。
	using value_type=T;
	using iterator=typename std::vector<T>::iterator;
	using const_iterator=typename std::vector<T>::const_iterator;
	std::vector<T> a;
	Sequence()=default;
	explicit Sequence(int n):a(checked_size(n)){}
	Sequence(int n,const T &value):a(checked_size(n),value){}
	explicit Sequence(std::vector<T> values):a(std::move(values)){}
	Sequence(std::initializer_list<T> values):a(values){}

	template<class U=T,std::enable_if_t<std::is_same_v<U,char>,int> = 0>
	explicit Sequence(std::string_view s):a(s.begin(),s.end()){}

	int size() const{return static_cast<int>(a.size());}
	bool empty() const{return a.empty();}
	auto begin(){return a.begin();}
	auto end(){return a.end();}
	auto begin() const{return a.begin();}
	auto end() const{return a.end();}
	decltype(auto) operator[](int i){return a.at(i-Base);}
	decltype(auto) operator[](int i) const{return a.at(i-Base);}
	void resize(int n){a.resize(checked_size(n));}
	void resize(int n,const T &value){a.resize(checked_size(n),value);}
	void reserve(int n){a.reserve(checked_size(n));}

	template<class... Args>
	decltype(auto) emplace_back(Args &&...args){
		return a.emplace_back(std::forward<Args>(args)...);
	}

	decltype(auto) front(){return a.front();}
	decltype(auto) front() const{return a.front();}
	decltype(auto) back(){return a.back();}
	decltype(auto) back() const{return a.back();}
	void clear(){a.clear();}
	void push_back(const T &value){a.push_back(value);}
	void push_back(T &&value){a.push_back(std::move(value));}
	void pop_back(){
		assert(!a.empty());
		a.pop_back();
	}

	// 如 a.filter([](int x){return x>0;}).map([](int x){return 1LL*x*x;})。
	template<class F>
	auto map(F &&f) const{
		using U=std::decay_t<decltype(std::invoke(f,a[0]))>;
		Sequence<U,Base> result;
		result.reserve(size());
		for(const auto &x:a) result.emplace_back(std::invoke(f,x));
		return result;
	}

	template<class Pred>
	Sequence filter(Pred &&keep) const{
		Sequence result;
		for(const auto &x:a)
			if(keep(x)) result.push_back(x);
		return result;
	}

	// 只取闭区间 [l,r]。l=r+1 表示空段。
	Sequence slice(int l,int r) const{
		l-=Base;
		r-=Base;
		if(l<0||r<l-1||r>=size()) throw std::out_of_range("invalid slice");
		return Sequence(std::vector<T>(a.begin()+l,a.begin()+(r+1)));
	}

	template<class Info,class Op=std::plus<>>
	Info fold(Info init,Op op={}) const{
		for(const auto &x:a) init=op(std::move(init),x);
		return init;
	}

	// sort 与 reverse 直接修改本对象；升序为默认顺序。
	template<class Compare=std::less<>>
	void sort(Compare comp={}){
		seq::sort_detail::sort_values(a,std::move(comp));
	}

	void reverse(){std::reverse(a.begin(),a.end());}

	template<class S=seq::Accum<T>>
	S sum() const{
		S total{};
		for(const auto &value:a) total=total+S(value);
		return total;
	}

	std::optional<T> min() const{
		if(a.empty()) return std::nullopt;
		return static_cast<T>(*std::min_element(a.begin(),a.end()));
	}

	std::optional<T> max() const{
		if(a.empty()) return std::nullopt;
		return static_cast<T>(*std::max_element(a.begin(),a.end()));
	}

private:
	template<class Input>
	static std::vector<T> read_values(int n,int off,Input &in){
		std::vector<T> v;
		v.reserve(checked_size(n)+off);
		if(off) v.emplace_back();
		for(int i=0;i<n;++i){
			T x{};
			if(!(in>>x)) throw std::runtime_error("incomplete sequence");
			v.push_back(std::move(x));
		}
		return v;
	}

public:
	// auto a=Sequence<int>::read(n); read_1based 返回 b[1..n]，b[0] 空置。
	template<class Input=std::istream>
	static Sequence read(int n,Input &in=std::cin){
		return Sequence(read_values(n,0,in));
	}

	template<class Input=std::istream>
	static std::vector<T> read_1based(int n,Input &in=std::cin){
		return read_values(n,1,in);
	}

	template<class Output=std::ostream>
	void print(std::string_view sep=" ",Output &out=std::cout) const{
		for(int i=0;i<size();++i){
			if(i) out<<sep;
			out<<a[i];
		}
		out<<'\n';
	}

	template<class S=seq::Accum<T>>
	std::vector<S> prefix_sum() const{
		std::vector<S> p(a.size()+1);
		for(int i=0;i<size();++i) p[i+1]=p[i]+S(a[i]);
		return p;
	}

	template<class S=seq::Accum<T>>
	std::vector<S> suffix_sum() const{
		std::vector<S> s(a.size()+1);
		for(int i=size();i-->0;) s[i]=S(a[i])+s[i+1];
		return s;
	}

	template<class S=seq::Accum<T>>
	std::vector<S> diff() const{
		std::vector<S> d;
		d.reserve(a.size());
		for(int i=0;i<size();++i) d.push_back(i?S(a[i])-S(a[i-1]):S(a[i]));
		return d;
	}

	template<class Compare=std::less<>>
	auto compress(Compare comp={}) const{
		auto result=seq::compress(a,comp);
		shift_positions(result.first);
		return result;
	}

	template<class Compare=std::less<>>
	auto unique_sorted(Compare comp={}) const{
		return seq::unique_sorted(a,comp);
	}

	template<class Compare=std::less<>>
	auto arg_sort(Compare comp={}) const{
		auto p=seq::arg_sort(a,comp);
		shift_positions(p);
		return p;
	}

	auto run_length_encode() const{return seq::run_length_encode(a);}

	// 原地循环移位；负 k 表示反向，包含 LLONG_MIN。
	void rotate_left(long long k){
		if(a.empty()) return;
		auto shift=k%size();
		if(shift<0) shift+=size();
		std::rotate(a.begin(),a.begin()+shift,a.end());
	}

	void rotate_right(long long k){
		if(!a.empty()) rotate_left(-(k%size()));
	}

	bool is_sorted() const{return std::is_sorted(a.begin(),a.end());}
	bool is_strictly_increasing() const{
		return std::adjacent_find(a.begin(),a.end(),[](const auto &x,const auto &y){return !(x<y);})==a.end();
	}
	bool is_palindrome() const{return std::equal(a.begin(),a.begin()+size()/2,a.rbegin());}
	bool is_permutation(int off=Base) const{return seq::normalize_perm(a,off).has_value();}

	// 扩展 sequence/stats.hpp
	template<class Compare=std::less<>>
	auto inversions(Compare comp={}) const;
	int mex() const;
	auto mode() const;
	auto majority_element() const;
	auto freq_map() const;
	int count_distinct() const;

	// 扩展 sequence/window.hpp
	auto prev_smaller(bool strict=true) const;
	auto next_smaller(bool strict=true) const;
	auto prev_greater(bool strict=true) const;
	auto next_greater(bool strict=true) const;
	auto sliding_min(int k) const;
	auto sliding_max(int k) const;
	auto max_subarray_sum() const;
	auto largest_rectangle() const;

	// 扩展 sequence/dp.hpp
	auto lis(bool strict=true) const;
	auto lds(bool strict=true) const;
	auto lcs(const Sequence &b) const;
	auto edit_distance(const Sequence &b) const;
	int edit_distance(const Sequence &b,int limit) const;
	auto cartesian_tree(bool is_min=true) const;
	auto build_cdq_pairs() const;

	// 扩展 sequence/range.hpp
	template<class Op>
	auto build_st(Op op) const;
	auto build_fenwick() const;
	auto build_range_fenwick() const;
	template<class Op>
	auto build_segtree(Op op,T identity) const;
	template<class Tag>
	auto build_lazy_segtree() const;
	template<class Info,class Tag>
	auto build_lazy_segtree() const;
	auto build_persistent_segtree() const;
	auto build_wavelet_matrix() const;
	template<class Add,class Remove,class Report>
	void mo_query(const std::vector<std::pair<int,int>> &qs,Add add,Remove remove,Report report) const;
	template<class Add,class Remove,class Report>
	void mo_query(const std::vector<std::pair<int,T>> &updates,const std::vector<std::array<int,3>> &qs,Add add,
	    Remove remove,Report report) const;

	// 扩展 sequence/permutation.hpp
	auto inv_perm(int off=Base) const;
	auto compose(const Sequence &b,int off=Base) const;
	auto perm_cycles(int off=Base) const;
	auto perm_pow(long long k,int off=Base) const;
	auto perm_sign(int off=Base) const;
	auto cantor_rank(int off=Base) const;
	static auto cantor_unrank(int n,unsigned long long k,int off=Base);
	static auto cantor_unrank_largest(int n,unsigned long long k,int off=Base);

	// 扩展 sequence/string.hpp
	int min_period() const;
	auto kmp_pi() const;
	auto kmp_find(const Sequence &pattern) const;
	auto z_func() const;
	auto manacher() const;
	auto rolling_hash() const;
	template<class Encode>
	auto rolling_hash(Encode encode) const;
	auto suffix_array() const;
	auto build_sam() const;
	auto build_pam() const;
	static auto build_ac_automaton(const std::vector<std::vector<T>> &patterns);
	auto min_rotation() const;
	auto lyndon_factorization() const;

	// 扩展 polynomial/fft.hpp
	auto fft_mul(const Sequence &b) const;

	// 扩展 polynomial/ntt.hpp
	auto ntt_mul(const Sequence &b,int mod=998244353) const;

	// 扩展 polynomial/fwt.hpp
	auto fwt_or(const Sequence &b) const;
	auto fwt_and(const Sequence &b) const;
	auto fwt_xor(const Sequence &b) const;

	// 扩展 polynomial/fps.hpp
	auto poly_inv(int n,int mod=998244353) const;
	auto poly_ln(int n,int mod=998244353) const;
	auto poly_exp(int n,int mod=998244353) const;
	auto poly_pow(unsigned long long k,int n,int mod=998244353) const;
	auto poly_div_mod(const Sequence &b,int mod=998244353) const;

	// 扩展 polynomial/bm.hpp
	auto berlekamp_massey(int mod=998244353) const;

	// 扩展 polynomial/recurrence.hpp
	auto linear_recurrence_kth(unsigned long long k,int mod=998244353) const;
	auto linear_recurrence_kth(const Sequence &coeff,unsigned long long k,int mod=998244353) const;

	// 扩展 sequence/bit.hpp
	auto xor_basis() const;
	auto max_xor_pair() const;
	auto sos_dp() const;
	auto inverse_sos() const;
	auto subset_convolution(const Sequence &b) const;
	// 扩展结束
};
} // 命名空间 cp

#endif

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

#ifndef OTOMACHI_STRING_KMP_HPP
#define OTOMACHI_STRING_KMP_HPP

namespace cp::seq{
// 字符也可以是任意可比较的序列元素。前缀函数和 Z 函数只存长度，不加占位。
template<class S>
std::vector<int> kmp_pi(const S &s){
	std::vector<int> p(s.size());
	for(int i=1,j=0;i<int(s.size());++i){
		while(j&&!(s[i]==s[j])) j=p[j-1];
		if(s[i]==s[j]) ++j;
		p[i]=j;
	}
	return p;
}

// 最小正周期允许最后一段不完整。空串返回 0；整段重复另检查 size()%period。
template<class S>
int min_period(const S &s){
	return s.empty()?0:int(s.size())-kmp_pi(s).back();
}

template<class S,class P>
std::vector<int> kmp_find(const S &s,const P &pattern,int base=0){
	assert(base==0||base==1);
	std::vector<int> hits;
	if(pattern.size()>s.size()) return hits;
	if(pattern.empty()){
		hits.resize(s.size()+1);
		std::iota(hits.begin(),hits.end(),base);
		return hits;
	}
	auto p=kmp_pi(pattern);
	for(int i=0,j=0;i<int(s.size());++i){
		while(j&&!(s[i]==pattern[j])) j=p[j-1];
		if(s[i]==pattern[j]) ++j;
		if(j==int(p.size())){
			hits.push_back(i+1-j+base);
			j=p[j-1];
		}
	}
	return hits;
}

template<class S>
std::vector<int> z_func(const S &s){
	int n=s.size();
	std::vector<int> z(n);
	if(n) z[0]=n;
	for(int i=1,l=0,r=0;i<n;++i){
		if(i<r){
			// 匹配在已知区间内结束，无需再比较右端字符。
			z[i]=z[i-l];
			if(z[i]<r-i) continue;
			z[i]=r-i;
		}
		while(i+z[i]<n&&s[z[i]]==s[i+z[i]]) ++z[i];
		if(i+z[i]>r) l=i,r=i+z[i];
	}
	return z;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::min_period() const{return seq::min_period(s);}
inline auto String::kmp_pi() const{return seq::kmp_pi(s);}
inline auto String::kmp_find(std::string_view pattern) const{return seq::kmp_find(s,pattern,base);}
inline auto String::z_func() const{return seq::z_func(s);}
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

#ifndef OTOMACHI_STRING_HASH_HPP
#define OTOMACHI_STRING_HASH_HPP

namespace cp::seq{
class DoubleHash{
	static constexpr std::array<unsigned,2> mods{1000000007,1000000009};
	static constexpr unsigned base=911382323;
	using Pair=std::array<unsigned,2>;
	std::vector<Pair> p_,h_;
	int first_;

public:
	template<class S,class Encode>
	DoubleHash(const S &s,Encode encode,int first=0):p_(s.size()+1),h_(s.size()+1),first_(first){
		assert(first==0||first==1);
		p_[0]={1,1};
		for(std::size_t i=0;i<s.size();++i){
			std::uint64_t x=encode(s[i]); // 混合高低位；调用者可传自己的字符编码
			x+=0x9e3779b97f4a7c15ULL;
			x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
			x=(x^(x>>27))*0x94d049bb133111ebULL;
			x^=x>>31;
			for(int j=0;j<2;++j){
				p_[i+1][j]=std::uint64_t(p_[i][j])*base%mods[j];
				h_[i+1][j]=(std::uint64_t(h_[i][j])*base+x%mods[j]+1)%mods[j];
			}
		}
	}

	int size() const{return int(h_.size())-1;}

	// 闭区间；get(l,l-1) 为空串。比较结果有哈希碰撞可能。
	Pair get(int l,int r) const{
		l-=first_;
		r-=first_;
		assert(0<=l&&l<=r+1&&r<size());
		Pair ans{};
		for(int j=0;j<2;++j){
			unsigned cut=std::uint64_t(h_[l][j])*p_[r+1-l][j]%mods[j];
			ans[j]=(h_[r+1][j]+mods[j]-cut)%mods[j];
		}
		return ans;
	}

	// 两个后缀的 LCP 用区间哈希二分，O(log n)，可跨使用相同编码的两个对象。
	int lcp(int i,const DoubleHash &other,int j) const{
		assert(first_<=i&&i-first_<=size()&&other.first_<=j&&j-other.first_<=other.size());
		int lo=0,hi=std::min(size()-(i-first_),other.size()-(j-other.first_));
		if(this==&other&&i==j) return hi;
		if(!hi||get(i,i)!=other.get(j,j)) return 0;
		lo=1;
		while(lo<hi){
			int m=lo+(hi-lo+1)/2;
			if(get(i,i+m-1)==other.get(j,j+m-1))
				lo=m;
			else
				hi=m-1;
		}
		return lo;
	}

	int lcp(int i,int j) const{return lcp(i, *this,j);}
};

template<class S,class Encode=std::hash<typename S::value_type>>
DoubleHash rolling_hash(const S &s,Encode encode={},int first=0){
	return DoubleHash(s,std::move(encode),first);
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::rolling_hash() const{return seq::rolling_hash(s,std::hash<char>{},base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_SUFFIX_HPP
#define OTOMACHI_STRING_SUFFIX_HPP

namespace cp::seq{
class SuffixLCP{
	std::vector<int> rank_;
	int base_;
	std::vector<std::vector<int>> table_;

public:
	SuffixLCP(const std::vector<int> &rank,const std::vector<int> &height,int base=0):rank_(rank),base_(base){
		assert(base==0||base==1);
		int n=rank.size();
		table_.push_back(height);
		for(int k=1;(1LL<<k)<=n;++k){
			int half=1<<(k-1),count=n-2*half+1;
			std::vector<int> row(count);
			for(int i=0;i<count;++i) row[i]=std::min(table_.back()[i],table_.back()[i+half]);
			table_.push_back(std::move(row));
		}
	}

	int query(int i,int j) const{
		int n=rank_.size();
		if(!n){
			assert(i==j&&(i==0||i==1));
			return 0;
		}
		i-=base_;
		j-=base_;
		assert(0<=i&&i<=n&&0<=j&&j<=n);
		if(i==j) return n-i;
		if(i==n||j==n) return 0;
		int l=rank_[i],r=rank_[j];
		if(l>r) std::swap(l,r);
		int k=31-__builtin_clz(unsigned(r-l));
		return std::min(table_[k][l+1],table_[k][r-(1<<k)+1]);
	}
};

struct SuffixData{
	// sa[r] 是第 r 小后缀的起点。rank[sa[r]-base]==r，r 始终从 0 开始。
	std::vector<int> sa,rank,height;

	// 按需建 height 的 RMQ，O(n log n) 时间与空间，随后 query(i,j) 精确 O(1)。
	// 原串是第 rank[0] 小的后缀，其起点就是 base。仍可用三个变量结构化绑定。
	SuffixLCP lcp_index() const{return SuffixLCP(rank,height,sa.empty()?0:sa[rank[0]]);}
};

// 字节串用 SA-IS 在线性时间内构建，其他序列先离散化。height[r]=LCP(sa[r-1],sa[r])。
namespace suffix_detail{
// 输入以唯一最小的 0 结尾。先排出各桶中的 LMS 后缀，再由左右两次扫描诱导其余后缀。
inline std::vector<int> induced(const std::vector<int> &key,int alphabet){
	const int n=int(key.size());
	if(n==1) return {0};
	std::vector<unsigned char> small(n);
	small.back()=1;
	for(int i=n-2;i>=0;--i) small[i]=key[i]==key[i+1]?small[i+1]:key[i]<key[i+1];
	auto is_lms=[&](int i){
		return i>0&&small[i]&&!small[i-1];
	};

	std::vector<int> lms,boundary(alphabet+1),cur(alphabet),sa(n);
	for(int i=0;i<n;++i){
		++boundary[key[i]+1];
		if(is_lms(i)) lms.push_back(i);
	}
	std::partial_sum(boundary.begin(),boundary.end(),boundary.begin());
	auto induce=[&](const std::vector<int> &order){
		std::fill(sa.begin(),sa.end(),-1);
		std::copy(boundary.begin()+1,boundary.end(),cur.begin());
		for(auto it=order.rbegin();it!=order.rend();++it) sa[--cur[key[*it]]]=*it;
		std::copy_n(boundary.begin(),alphabet,cur.begin());
		for(int i=0;i<n;++i){
			int j=sa[i]-1;
			if(j>=0&&!small[j]) sa[cur[key[j]]++]=j;
		}
		std::copy(boundary.begin()+1,boundary.end(),cur.begin());
		for(int i=n-1;i>=0;--i){
			int j=sa[i]-1;
			if(j>=0&&small[j]) sa[--cur[key[j]]]=j;
		}
	};
	induce(lms);
	if(lms.size()==1) return sa;

	// LMS 位置不相邻，可用 i/2 存放编号。子串包含下一个 LMS 字符。
	auto equal=[&](int a,int b){
		for(int d=0;;++d){
			if(key[a+d]!=key[b+d]||small[a+d]!=small[b+d]) return false;
			if(d&&is_lms(a+d)) return true;
		}
	};
	std::vector<int> name((n+1)/2);
	int last=-1,classes=0;
	for(int i:sa){
		if(!is_lms(i)) continue;
		if(last<0||!equal(last,i)) ++classes;
		name[i/2]=classes-1;
		last=i;
	}
	std::vector<int> order(lms.size());
	if(classes==int(lms.size())){
		for(int i:lms) order[name[i/2]]=i;
	} else{
		for(size_t i=0;i<lms.size();++i) order[i]=name[lms[i]/2];
		order=induced(order,classes);
		for(int &i:order) i=lms[i];
	}
	induce(order);
	return sa;
}
} // 命名空间 suffix_detail

template<class S,class Sort>
SuffixData make_suffix_array(const S &s,Sort sort_indices,int base=0){
	assert(base==0||base==1);
	int n=s.size();
	SuffixData out;
	if(!n) return out;
	auto &a=out.sa;
	auto &rk=out.rank;
	std::vector<int> key(n+1);
	int classes=0;
	using T=std::decay_t<decltype(s[0])>;
	if constexpr(std::is_integral_v<T>&&sizeof(T)==1){
		// char 的符号性因平台而异，保留元素自身的比较规则。
		for(int i=0;i<n;++i) key[i]=int(s[i])-int(std::numeric_limits<T>::min())+1;
		classes=256;
	} else{
		auto order=sort_indices(s);
		int last=-1;
		for(int i:order){
			if(last<0||s[last]<s[i]) ++classes;
			key[i]=classes;
			last=i;
		}
		if(classes==n) a=std::move(order);
	}
	if(a.empty()){
		a=suffix_detail::induced(key,classes+1);
		a.erase(a.begin()); // 去掉空后缀
	}
	rk.resize(n);
	out.height.resize(n);
	for(int i=0;i<n;++i) rk[a[i]]=i;
	for(int i=0,k=0;i<n;++i){
		int r=rk[i];
		if(!r){
			k=0;
			continue;
		}
		int j=a[r-1];
		while(i+k<n&&j+k<n&&s[i+k]==s[j+k]) ++k;
		out.height[r]=k;
		if(k) --k;
	}
	if(base)
		for(int &x:a) ++x;
	return out;
}

template<class S>
SuffixData suffix_array(const S &s,int base=0){
	return make_suffix_array(
	    s,
	    [](const auto &v){
		    std::vector<int> order(v.size());
		    std::iota(order.begin(),order.end(),0);
		    std::sort(order.begin(),order.end(),[&](int i,int j){return v[i]<v[j];});
		    return order;
	    },
	    base);
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::suffix_array() const{return seq::suffix_array(s,base);}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_STRING_LYNDON_HPP
#define OTOMACHI_STRING_LYNDON_HPP

namespace cp::seq{
template<class S>
int min_rotation(const S &s,int base=0){
	assert(base==0||base==1);
	const int n=s.size();
	if(!n) return base;
	int i=0,j=1,k=0;
	while(i<n&&j<n&&k<n){
		const auto &x=s[(std::size_t(i)+k)%n];
		const auto &y=s[(std::size_t(j)+k)%n];
		if(x==y){
			++k;
			continue;
		}
		if(y<x){
			i+=k+1;
			if(i==j) ++i;
		} else{
			j+=k+1;
			if(i==j) ++j;
		}
		k=0;
	}
	return std::min(i,j)+base;
}

// Duval，返回字典序非增的 Lyndon 因子的闭区间，O(n)。
template<class S>
std::vector<std::pair<int,int>> lyndon(const S &s,int base=0){
	assert(base==0||base==1);
	std::vector<std::pair<int,int>> out;
	int n=s.size();
	for(int i=0;i<n;){
		int j=i+1,k=i;
		while(j<n&&!(s[j]<s[k])){
			k=s[k]==s[j]?k+1:i;
			++j;
		}
		int len=j-k;
		while(i<=k){
			out.emplace_back(i+base,i+len-1+base);
			i+=len;
		}
	}
	return out;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::min_rotation() const{return seq::min_rotation(s,base);}
inline auto String::lyndon_factorization() const{return seq::lyndon(s,base);}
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

#ifndef OTOMACHI_STRING_ALL_HPP
#define OTOMACHI_STRING_ALL_HPP

#endif

#ifndef OTOMACHI_SEQUENCE_STRING_HPP
#define OTOMACHI_SEQUENCE_STRING_HPP

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::kmp_pi() const{
	return seq::kmp_pi(a);
}

template<class T,int Base>
auto Sequence<T,Base>::kmp_find(const Sequence &pattern) const{
	return seq::kmp_find(a,pattern.a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::z_func() const{
	return seq::z_func(a);
}

template<class T,int Base>
auto Sequence<T,Base>::manacher() const{
	return seq::manacher(a);
}

template<class T,int Base>
auto Sequence<T,Base>::rolling_hash() const{
	return seq::rolling_hash(a,std::hash<T>{},Base);
}

template<class T,int Base>
template<class Encode>
auto Sequence<T,Base>::rolling_hash(Encode encode) const{
	return seq::rolling_hash(a,std::move(encode),Base);
}

template<class T,int Base>
auto Sequence<T,Base>::suffix_array() const{
	return seq::make_suffix_array(a,[](const auto &v){return seq::arg_sort(v);},Base);
}

template<class T,int Base>
auto Sequence<T,Base>::build_sam() const{
	return seq::build_sam(a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::build_pam() const{
	return seq::build_pam(a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::build_ac_automaton(const std::vector<std::vector<T>> &patterns){
	return seq::build_ac(patterns);
}

template<class T,int Base>
auto Sequence<T,Base>::min_rotation() const{
	return seq::min_rotation(a,Base);
}

template<class T,int Base>
auto Sequence<T,Base>::lyndon_factorization() const{
	return seq::lyndon(a,Base);
}

template<class T,int Base>
int Sequence<T,Base>::min_period() const{
	return seq::min_period(a);
}
} // 命名空间 cp

#endif
