// 已内嵌 polynomial/fft.hpp polynomial/fwt.hpp polynomial/fps.hpp polynomial/recurrence.hpp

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

#ifndef OTOMACHI_POLYNOMIAL_BASIC_HPP
#define OTOMACHI_POLYNOMIAL_BASIC_HPP

// a[i] 是 x^i 的系数。保留末尾的零，方便指定形式幂级数项数。
// cp::Polynomial<long long> f{1,2,3}; auto d=f.derivative(); // f.eval(2)==17，d 的系数为 {2,6}
// 基础运算沿用系数类型 T。需要模卷积时粘贴 polynomial/ntt.hpp，使用 f.ntt_mul(g,mod)。
namespace cp{
// Base 只影响 [] 等位置接口。coeff(i) 始终取 x^i 的系数。
template<class T,int Base=0>
struct Polynomial:Sequence<T,Base>{
	using Sequence<T,Base>::Sequence;
	using Sequence<T,Base>::a;
	using Sequence<T,Base>::size;

	template<class Input=std::istream>
	static Polynomial read(int n,Input &in=std::cin){
		return Polynomial(Sequence<T,Base>::read(n,in).a);
	}

	// 零多项式的次数为 -1。越界的项一律视为零。
	int degree() const{
		int i=size()-1;
		while(i>=0&&a[i]==T{}) --i;
		return i;
	}

	void trim(){a.resize(degree()+1);}
	T coeff(int i) const{return i>=0&&i<size()?a[i]:T{};}

	// 保留前 n 项，缺项补零。
	Polynomial prefix(int n) const{
		if(n<0) throw std::invalid_argument("negative series length");
		Polynomial f(n);
		std::copy_n(a.begin(),std::min(n,size()),f.a.begin());
		return f;
	}

	T eval(const T &x) const{
		T v{};
		for(int i=size();i-->0;) v=v*x+a[i];
		return v;
	}

	Polynomial derivative() const{
		Polynomial d(std::max(0,size()-1));
		for(int i=1;i<size();++i) d.a[i-1]=a[i]*T(i);
		return d;
	}

	Polynomial &operator+=(const Polynomial &b){
		if(size()<b.size()) this->resize(b.size());
		for(int i=0;i<b.size();++i) a[i]=a[i]+b.a[i];
		return *this;
	}

	Polynomial &operator-=(const Polynomial &b){
		if(size()<b.size()) this->resize(b.size());
		for(int i=0;i<b.size();++i) a[i]=a[i]-b.a[i];
		return *this;
	}

	friend Polynomial operator+(Polynomial a,const Polynomial &b){
		a+=b;
		return a;
	}

	friend Polynomial operator-(Polynomial a,const Polynomial &b){
		a-=b;
		return a;
	}
};
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_TRANSFORM_SIZE_HPP
#define OTOMACHI_POLYNOMIAL_TRANSFORM_SIZE_HPP

// FFT、NTT、FWT 都补齐到不小于所需长度的最小二次幂。
namespace cp::seq::poly_detail{
inline std::size_t padded(std::size_t need){
	std::size_t n=1;
	while(n<need){
		if(n>std::numeric_limits<std::size_t>::max()/2) throw std::length_error("transform too large");
		n*=2;
	}
	return n;
}
} // 命名空间 cp::seq::poly_detail

#endif

#ifndef OTOMACHI_POLYNOMIAL_FFT_HPP
#define OTOMACHI_POLYNOMIAL_FFT_HPP

// cp::Polynomial<int> f{1,2},g{3,4}; auto h=f.fft_mul(g); // {3,10,8}
namespace cp::seq{
namespace poly_detail{
template<class V>
void bit_reverse(V &a){
	for(std::size_t i=1,j=0;i<a.size();++i){
		auto k=a.size()/2;
		for(;j&k;k/=2) j^=k;
		j^=k;
		if(i<j) std::swap(a[i],a[j]);
	}
}
} // 命名空间 poly_detail

// FFT：浮点序列返回 long double，整数序列四舍五入到 long long。
// 系数过大时浮点误差可超过 0.5；需要严格模运算时使用 ntt_mul。O(N log N)。
template<class S,class R>
auto fft_mul(const S &a,const R &b){
	using A=typename S::value_type;
	using B=typename R::value_type;
	using Out=std::conditional_t<std::is_integral_v<A>&&std::is_integral_v<B>,long long,long double>;
	using C=std::complex<long double>;
	std::vector<Out> ans;
	if(a.empty()||b.empty()) return ans;
	auto n=poly_detail::padded(a.size()+b.size()-1);
	std::vector<C> f(n),g(n);
	for(std::size_t i=0;i<a.size();++i) f[i]=static_cast<long double>(a[i]);
	for(std::size_t i=0;i<b.size();++i) g[i]=static_cast<long double>(b[i]);
	auto transform=[&](std::vector<C> &x,bool inverse){
		poly_detail::bit_reverse(x);
		for(std::size_t h=1;h<n;h*=2){
			long double angle=(inverse?-1:1)*std::acos(-1.0L)/h;
			C step=std::polar(1.0L,angle);
			for(std::size_t i=0;i<n;i+=2*h){
				C w=1;
				for(std::size_t j=0;j<h;++j){
					C s=x[i+j],t=x[i+h+j]*w;
					x[i+j]=s+t;
					x[i+h+j]=s-t;
					w*=step;
				}
			}
		}
	};
	transform(f,false);
	transform(g,false);
	for(std::size_t i=0;i<n;++i) f[i]*=g[i];
	transform(f,true);
	ans.resize(a.size()+b.size()-1);
	for(std::size_t i=0;i<ans.size();++i){
		long double x=f[i].real()/n;
		if constexpr(std::is_integral_v<Out>){
			x=std::round(x);
			if(x<-std::ldexp(1.0L,63)||x>=std::ldexp(1.0L,63))
				throw std::overflow_error("FFT coefficient out of range");
			ans[i]=static_cast<long long>(x);
		} else
			ans[i]=x;
	}
	return ans;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::fft_mul(const Sequence &b) const{
	return seq::fft_mul(a,b.a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_FWT_HPP
#define OTOMACHI_POLYNOMIAL_FWT_HPP

// cp::Polynomial<long long> f{1,2},g{3,4}; auto h=f.fwt_xor(g); // {11,10}
namespace cp::seq{
namespace poly_detail{
enum class BitOp{Or,And,Xor};

// 只有模整数可以把除法换成乘逆元。大整数等自定义类型要逐层精确除以 2。
template<class T,class=void>
inline constexpr bool modular=false;
template<class T>
inline constexpr bool modular<T,std::void_t<decltype(T::mod()),decltype(std::declval<T>().inv())>> = true;

template<BitOp op,bool inverse,class T>
void bit_transform(std::vector<T> &a){
	for(std::size_t k=1;k<a.size();k*=2)
		for(std::size_t i=0;i<a.size();i+=2*k)
			for(std::size_t j=0;j<k;++j){
				T x=a[i+j],y=a[i+j+k];
				if constexpr(op==BitOp::Or){
					a[i+j+k]=inverse?y-x:y+x;
				} else if constexpr(op==BitOp::And){
					a[i+j]=inverse?x-y:x+y;
				} else if constexpr(std::is_integral_v<T>){
					using W=std::conditional_t<(sizeof(T)<=4),long long,__int128>;
					W u=W(x)+y,v=W(x)-y;
					if(inverse){
						u/=2;
						v/=2;
					}
					if(u<std::numeric_limits<T>::lowest()||u>std::numeric_limits<T>::max()||
					    v<std::numeric_limits<T>::lowest()||v>std::numeric_limits<T>::max())
						throw std::overflow_error("FWT coefficient out of range");
					a[i+j]=T(u);
					a[i+j+k]=T(v);
				} else{
					a[i+j]=x+y;
					a[i+j+k]=x-y;
					if constexpr(op==BitOp::Xor&&inverse&&!modular<T>){
						a[i+j]=a[i+j]/T(2);
						a[i+j+k]=a[i+j+k]/T(2);
					}
				}
			}
	// 模域中的逆变换最后统一归一化，一次求逆即可。
	if constexpr(modular<T>&&inverse&&op==BitOp::Xor){
		if(a.size()>1){
			T half=T(1)/T(2),scale=half;
			for(std::size_t k=2;k<a.size();k*=2) scale=scale*half;
			for(T &x:a) x=x*scale;
		}
	}
}

template<BitOp op,class S,class R>
auto bit_convolve(const S &a,const R &b){
	using T=typename S::value_type;
	if(a.empty()||b.empty()) return std::vector<T>{};
	auto n=padded(std::max(a.size(),b.size()));
	std::vector<T> x(a.begin(),a.end()),y(b.begin(),b.end());
	x.resize(n);
	y.resize(n);
	bit_transform<op,false>(x);
	bit_transform<op,false>(y);
	for(std::size_t i=0;i<n;++i) x[i]=x[i]*y[i];
	bit_transform<op,true>(x);
	return x;
}
} // 命名空间 poly_detail

// 位卷积，长度补到不小于两个输入的最小二次幂。整数中间结果须可表示；模域 XOR 要求 2 可逆。
template<class S,class R>
auto fwt_or(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::Or>(a,b);
}

template<class S,class R>
auto fwt_and(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::And>(a,b);
}

template<class S,class R>
auto fwt_xor(const S &a,const R &b){
	return poly_detail::bit_convolve<poly_detail::BitOp::Xor>(a,b);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::fwt_or(const Sequence &b) const{
	return seq::fwt_or(a,b.a);
}

template<class T,int Base>
auto Sequence<T,Base>::fwt_and(const Sequence &b) const{
	return seq::fwt_and(a,b.a);
}

template<class T,int Base>
auto Sequence<T,Base>::fwt_xor(const Sequence &b) const{
	return seq::fwt_xor(a,b.a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_MOD_COEFF_HPP
#define OTOMACHI_POLYNOMIAL_MOD_COEFF_HPP

// 系数按升幂给出，模运算的结果规范到 [0,mod)。
namespace cp::seq::poly_detail{
using Poly=std::vector<int>;

inline int inv(int a,int p){
	long long x=a,y=p,u=1,v=0;
	while(y){
		auto q=x/y;
		auto r=x%y;
		x=y;
		y=r;
		auto t=u-q*v;
		u=v;
		v=t;
	}
	if(x!=1) throw std::domain_error("coefficient is not invertible");
	return int((u%p+p)%p);
}

inline void check_mod(int p){
	if(p<2) throw std::invalid_argument("expected modulus >= 2");
}

template<class T>
int residue(const T &x,int p){
	if constexpr(std::is_integral_v<T>){
		if constexpr(std::is_signed_v<T>){
			if(x>=0&&x<p) return int(x);
			using Wide=std::conditional_t<(sizeof(T)<=8),long long,__int128>;
			auto r=Wide(x)%p;
			return int(r<0?r+p:r);
		} else
			return int(x%static_cast<unsigned>(p));
	} else
		return int(x.val()%static_cast<unsigned>(p));
}

template<class S>
Poly normalize(const S &s,int p){
	check_mod(p);
	Poly a;
	a.reserve(s.size());
	for(auto x:s) a.push_back(residue(x,p));
	return a;
}
} // 命名空间 cp::seq::poly_detail

#endif

#ifndef OTOMACHI_POLYNOMIAL_NTT_HPP
#define OTOMACHI_POLYNOMIAL_NTT_HPP

// cp::Polynomial<int> f{1,2},g{3,4}; auto h=f.ntt_mul(g,7); // {3,3,1}
namespace cp::seq{
namespace poly_detail{
inline int power(int a,int k,int p){
	long long x=a,r=1;
	for(;k;k>>=1,x=x*x%p)
		if(k&1) r=r*x%p;
	return int(r);
}

// 正变换按频率抽取，逆变换按时间抽取。两者之间保持相同的位逆序，省掉重排。
// roots[h+j] 是长度 2h 时第 j 个旋转因子。较短层的偶数幂直接复用。
template<unsigned P>
struct NTT{
	Poly roots;

	explicit NTT(int len):roots(len){
		if(len<=1) return;
		roots[1]=1;
		for(int h=2;h<len;h*=2){
			unsigned step=power(3,(P-1)/(2*h),P);
			for(int i=h/2;i<h;++i){
				roots[2*i]=roots[i];
				roots[2*i+1]=mul(roots[i],step);
			}
		}
	}

	static unsigned mul(unsigned a,unsigned b){return 1ULL*a*b%P;}

	static unsigned add(unsigned a,unsigned b){
		unsigned x=a+b;
		return x>=P?x-P:x;
	}

	Poly forward(const Poly &src) const{
		int n=int(roots.size());
		Poly a(n);
		for(std::size_t i=0;i<src.size();++i) a[i]=unsigned(src[i])%P;
		for(int h=n/2;h;h/=2)
			for(int i=0;i<n;i+=2*h)
				for(int j=0;j<h;++j){
					unsigned x=a[i+j],y=a[i+j+h];
					a[i+j]=add(x,y);
					a[i+j+h]=mul(x+P-y,roots[h+j]);
				}
		return a;
	}

	void inverse(Poly &a) const{
		int n=int(a.size());
		for(int h=1;h<n;h*=2)
			for(int i=0;i<n;i+=2*h)
				for(int j=0;j<h;++j){
					unsigned x=a[i+j],y=mul(a[i+j+h],roots[h+j]);
					a[i+j]=add(x,y);
					a[i+j+h]=add(x,P-y);
				}
		std::reverse(a.begin()+1,a.end());
		unsigned scale=P-(P-1)/n;
		for(int &x:a) x=mul(x,scale);
	}
};

template<unsigned P>
Poly prime_mul(const Poly &a,const Poly &b,int len){
	NTT<P> plan(len);
	auto f=plan.forward(a);
	if(&a==&b){
		for(int &x:f) x=plan.mul(x,x);
	} else{
		auto g=plan.forward(b);
		for(int i=0;i<len;++i) f[i]=plan.mul(f[i],g[i]);
	}
	plan.inverse(f);
	f.resize(a.size()+b.size()-1);
	return f;
}

inline Poly mul(const Poly &a,const Poly &b,int p){
	if(a.empty()||b.empty()) return {};
	if(std::min(a.size(),b.size())<=16){
		Poly c(a.size()+b.size()-1);
		for(std::size_t i=0;i<a.size();++i)
			for(std::size_t j=0;j<b.size();++j) c[i+j]=int((c[i+j]+1LL*a[i]*b[j])%p);
		return c;
	}
	auto n=padded(a.size()+b.size()-1);
	constexpr int A=167772161,B=469762049,C=1224736769;
	if((p-1)%n==0){
		if(p==998244353) return prime_mul<998244353>(a,b,int(n));
		if(p==A) return prime_mul<A>(a,b,int(n));
		if(p==B) return prime_mul<B>(a,b,int(n));
		if(p==C) return prime_mul<C>(a,b,int(n));
	}
	if(n>(1u<<24)) throw std::length_error("CRT-NTT length exceeds 2^24");
	// 系数非负且有上界。按实际需要选择一个、两个或三个 NTT 素数。
	int max_a=*std::max_element(a.begin(),a.end());
	int max_b=&a==&b?max_a:*std::max_element(b.begin(),b.end());
	const auto bound=__int128(std::min(a.size(),b.size()))*max_a*max_b;
	auto x=prime_mul<A>(a,b,int(n));
	if(bound<A){
		for(int &v:x) v%=p;
		return x;
	}
	auto y=prime_mul<B>(a,b,int(n));
	static const int ib=inv(A,B);
	auto low=[&](std::size_t i){
		long long k=(y[i]-x[i]+B)*1LL*ib%B;
		return x[i]+k*A;
	};
	if(bound<1LL*A*B){
		for(std::size_t i=0;i<x.size();++i) x[i]=int(low(i)%p);
		return x;
	}
	auto z=prime_mul<C>(a,b,int(n));
	static const int ic=inv(int(1LL*A*B%C),C);
	const long long scale=1LL*A*B%p;
	for(std::size_t i=0;i<x.size();++i){
		long long v=low(i);
		long long t=(z[i]-v%C+C)*ic%C;
		x[i]=int((v+scale*t)%p);
	}
	return x;
}

inline Poly trunc_mul(const Poly &a,const Poly &b,int n,int p){
	auto c=mul(a,b,p);
	c.resize(n);
	return c;
}
} // 命名空间 poly_detail

// 任意 2..INT_MAX 模数；常见 NTT 素数直接变换，其他模数按需做多模 CRT。
// 三模 CRT 支持补齐长度 <= 2^24，此范围内整数卷积系数小于三模乘积。
template<class S,class R>
auto ntt_mul(const S &a,const R &b,int mod=998244353){
	auto x=poly_detail::normalize(a,mod);
	if constexpr(std::is_same_v<S,R>)
		if(std::addressof(a)==std::addressof(b)) return poly_detail::mul(x,x,mod);
	return poly_detail::mul(x,poly_detail::normalize(b,mod),mod);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::ntt_mul(const Sequence &b,int mod) const{
	return seq::ntt_mul(a,b.a,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_FPS_HPP
#define OTOMACHI_POLYNOMIAL_FPS_HPP

// n 为保留项数。cp::Polynomial<int> f{1,-1}; auto g=f.poly_inv(4); // {1,1,1,1}
namespace cp::seq{
namespace poly_detail{
inline void trim(Poly &a){
	while(!a.empty()&&!a.back()) a.pop_back();
}

inline void check_n(int n){
	if(n<0) throw std::invalid_argument("negative series length");
}

inline Poly inverse(const Poly &a,int n,int p){
	check_n(n);
	if(n==0) return {};
	if(a.empty()) throw std::domain_error("zero series");
	Poly b{inv(a[0],p)};
	while(int(b.size())<n){
		int k=int(std::min<long long>(n,2LL*b.size()));
		Poly prefix(a.begin(),a.begin()+std::min<std::size_t>(a.size(),k));
		// 对 998244353，循环卷积的回卷只影响已知的低半段。两次乘法共用 b 的频谱。
		if(p==998244353&&b.size()>=32&&b.size()<(1u<<23)){
			int h=int(b.size());
			NTT<998244353> plan(2*h);
			auto u=plan.forward(prefix),v=plan.forward(b);
			for(int i=0;i<2*h;++i) u[i]=plan.mul(u[i],v[i]);
			plan.inverse(u);
			std::fill(u.begin(),u.begin()+h,0);
			u=plan.forward(u);
			for(int i=0;i<2*h;++i) u[i]=plan.mul(u[i],v[i]);
			plan.inverse(u);
			b.resize(k);
			for(int i=h;i<k;++i) b[i]=u[i]?p-u[i]:0;
			continue;
		}
		auto e=trunc_mul(prefix,b,k,p);
		for(auto &x:e)
			if(x) x=p-x;
		e[0]=int((2LL+e[0])%p);
		b=trunc_mul(b,e,k,p);
	}
	return b;
}

inline Poly logarithm(const Poly &a,int n,int p){
	check_n(n);
	if(!n) return {};
	if(a.empty()||a[0]!=1) throw std::domain_error("log requires constant 1");
	Poly dif(std::min<std::size_t>(n,a.size())-1);
	for(int i=0;i<int(dif.size());++i) dif[i]=int(1LL*(i+1)*a[i+1]%p);
	auto q=trunc_mul(dif,inverse(a,n-1,p),n-1,p);
	// 批量求逆只用一次扩展欧几里得；积是单位当且仅当各因子都是单位。
	Poly ans(n);
	ans[0]=1;
	for(int i=1;i<n;++i) ans[i]=int(1LL*ans[i-1]*i%p);
	long long scale=inv(ans.back(),p);
	for(int i=n-1;i>0;--i){
		ans[i]=int(scale*ans[i-1]%p*q[i-1]%p);
		scale=scale*i%p;
	}
	ans[0]=0;
	return ans;
}
} // 命名空间 poly_detail

template<class S>
auto poly_inv(const S &a,int n,int mod=998244353){
	return poly_detail::inverse(poly_detail::normalize(a,mod),n,mod);
}

template<class S>
auto poly_ln(const S &a,int n,int mod=998244353){
	return poly_detail::logarithm(poly_detail::normalize(a,mod),n,mod);
}

// Newton 倍增。exp 要求常数项 0，ln 要求常数项 1；两者都要求 1..n-1 在模数下可逆。
template<class S>
auto poly_exp(const S &a,int n,int mod=998244353){
	auto f=poly_detail::normalize(a,mod);
	poly_detail::check_n(n);
	if(!n) return std::vector<int>{};
	if(!f.empty()&&f[0]) throw std::domain_error("exp requires constant 0");
	std::vector<int> b{1};
	while(int(b.size())<n){
		int k=int(std::min<long long>(n,2LL*b.size()));
		auto e=poly_detail::logarithm(b,k,mod);
		for(int i=0;i<k;++i) e[i]=int(((i<int(f.size())?f[i]:0)-e[i]+(long long)mod)%mod);
		e[0]=1;
		b=poly_detail::trunc_mul(b,e,k,mod);
	}
	return b;
}

// 非负整数幂，含 0^0=1；O(M(n) log(k+1))。不要求模数为质数。
template<class S>
auto poly_pow(const S &a,std::uint64_t k,int n,int mod=998244353){
	auto f=poly_detail::normalize(a,mod);
	poly_detail::check_n(n);
	if(!n) return std::vector<int>{};
	if(int(f.size())>n) f.resize(n);
	poly_detail::trim(f);
	std::vector<int> ans{1};
	if(k&&f.empty()) return std::vector<int>(n);
	auto product=[&](const auto &x,const auto &y){
		auto z=poly_detail::mul(x,y,mod);
		if(int(z.size())>n) z.resize(n);
		poly_detail::trim(z);
		return z;
	};
	for(;k;k>>=1){
		if(k&1) ans=product(ans,f);
		if(k>1) f=product(f,f);
	}
	ans.resize(n);
	return ans;
}

// 返回 {商,余式}，零多项式表示为空；除式首项系数须为单位。
template<class S,class R>
auto poly_div_mod(const S &a,const R &b,int mod=998244353){
	using namespace poly_detail;
	auto f=normalize(a,mod),g=normalize(b,mod);
	trim(f);
	trim(g);
	if(g.empty()) throw std::domain_error("zero divisor");
	if(f.size()<g.size()) return std::make_pair(Poly{},f);
	int k=int(f.size()-g.size()+1);
	Poly rf(f.rbegin(),f.rbegin()+k),rg(g.rbegin(),g.rend());
	auto q=trunc_mul(rf,inverse(rg,k,mod),k,mod);
	std::reverse(q.begin(),q.end());
	auto sub=mul(q,g,mod);
	for(std::size_t i=0;i<f.size();++i) f[i]=int((f[i]-sub[i]+(long long)mod)%mod);
	trim(f);
	return std::make_pair(q,f);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::poly_inv(int n,int mod) const{
	return seq::poly_inv(a,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_ln(int n,int mod) const{
	return seq::poly_ln(a,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_exp(int n,int mod) const{
	return seq::poly_exp(a,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_pow(unsigned long long k,int n,int mod) const{
	return seq::poly_pow(a,k,n,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::poly_div_mod(const Sequence &b,int mod) const{
	return seq::poly_div_mod(a,b.a,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_BM_HPP
#define OTOMACHI_POLYNOMIAL_BM_HPP

// cp::Polynomial<int> a{0,1,1,2,3,5}; auto c=a.berlekamp_massey(); // {1,1}
namespace cp::seq{

// O(n²)。在质数模下由前缀推得最短递推 c，a[i]=sum c[j]*a[i-1-j]。
template<class S>
auto berlekamp_massey(const S &src,int mod=998244353){
	auto a=poly_detail::normalize(src,mod);
	std::vector<int> cur{1},prev{1};
	int len=0,shift=1,last=1;
	for(int i=0;i<int(a.size());++i){
		__uint128_t acc=a[i];
		for(int j=1;j<=len;++j) acc+=1ULL*cur[j]*a[i-j];
		long long d=acc%mod;
		if(!d){
			++shift;
			continue;
		}
		bool grow=2LL*len<=i;
		std::vector<int> old;
		if(grow) old=cur;
		long long c=d*poly_detail::inv(last,mod)%mod;
		cur.resize(std::max(cur.size(),prev.size()+shift));
		for(int j=0;j<int(prev.size());++j){
			int diff=cur[j+shift]-int(c*prev[j]%mod);
			cur[j+shift]=diff<0?diff+mod:diff;
		}
		if(grow){
			len=i+1-len;
			prev=std::move(old);
			last=int(d);
			shift=1;
		} else
			++shift;
	}
	std::vector<int> out(len);
	for(int i=0;i<len;++i) out[i]=cur[i+1]?mod-cur[i+1]:0;
	return out;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::berlekamp_massey(int mod) const{
	return seq::berlekamp_massey(a,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_POLYNOMIAL_RECURRENCE_HPP
#define OTOMACHI_POLYNOMIAL_RECURRENCE_HPP

// cp::Polynomial<int> a{0,1,1,2,3,5}; auto x=a.linear_recurrence_kth(10); // 55
namespace cp::seq{

// Bostan–Mori，第 k 项从 0 计；给定 d 阶递推及最少 d 项初值，O(M(d) log(k+1))。
template<class S,class R,class=decltype(std::declval<const R &>().size())>
int linear_recurrence_kth(const S &src,const R &coeff,std::uint64_t k,int mod=998244353){
	using namespace poly_detail;
	auto a=normalize(src,mod),c=normalize(coeff,mod);
	if(k<a.size()) return a[std::size_t(k)];
	if(a.size()<c.size()) throw std::invalid_argument("too few initial values");
	if(c.empty()) return 0;
	a.resize(c.size());
	Poly q(c.size()+1);
	q[0]=1;
	for(std::size_t i=0;i<c.size();++i) q[i+1]=c[i]?mod-c[i]:0;
	auto p=trunc_mul(a,q,int(c.size()),mod);
	while(k){
		if(k<p.size()) p.resize(std::size_t(k)+1);
		if(k<q.size()) q.resize(std::size_t(k)+1);
		auto neg=q;
		for(std::size_t i=1;i<neg.size();i+=2)
			if(neg[i]) neg[i]=mod-neg[i];
		auto num=mul(p,neg,mod),den=mul(q,neg,mod);
		p.resize((num.size()+1-(k&1))/2);
		if(p.empty()) return 0;
		for(std::size_t i=0;i<p.size();++i) p[i]=num[2*i+(k&1)];
		for(std::size_t i=0;i<q.size();++i) q[i]=den[2*i];
		k>>=1;
	}
	return int(1LL*p[0]*inv(q[0],mod)%mod);
}

template<class S>
int linear_recurrence_kth(const S &a,std::uint64_t k,int mod=998244353){
	auto c=berlekamp_massey(a,mod);
	return linear_recurrence_kth(a,c,k,mod);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::linear_recurrence_kth(unsigned long long k,int mod) const{
	return seq::linear_recurrence_kth(a,k,mod);
}

template<class T,int Base>
auto Sequence<T,Base>::linear_recurrence_kth(const Sequence &coeff,unsigned long long k,int mod) const{
	return seq::linear_recurrence_kth(a,coeff.a,k,mod);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_POLYNOMIAL_HPP
#define OTOMACHI_SEQUENCE_POLYNOMIAL_HPP

// 同时扩展 cp::Sequence<T> 和 cp::Polynomial<T>。只用其中一项时直接包含对应头文件。

#endif
