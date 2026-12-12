// 已内嵌 sequence/stats.hpp sequence/window.hpp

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

#ifndef OTOMACHI_SEQUENCE_STATS_HPP
#define OTOMACHI_SEQUENCE_STATS_HPP

// 统计当前序列。众数并列时取较小值，主元素须严格超过一半。
// cp::Sequence<int> a{3,1,2,1}; auto cnt=a.inversions(); auto x=a.mode(); // 4 和 1
namespace cp::seq{
// 归并下标而非元素，支持不可复制的对象。已有序时 O(n)，最坏 O(n log n)。
template<class T,class Compare=std::less<>>
long long inversions(const std::vector<T> &a,Compare comp={}){
	if(std::is_sorted(a.begin(),a.end(),comp)) return 0;
	std::vector<int> id(a.size()),left(a.size()/2);
	std::iota(id.begin(),id.end(),0);
	auto solve=[&](auto &&self,int l,int r) -> long long{
		// 短段用插入排序，一次向右移动恰好消去一个逆序对。
		if(r-l<=16){
			long long pairs=0;
			for(int i=l+1;i<r;++i){
				int x=id[i],j=i;
				while(j>l&&comp(a[x],a[id[j-1]])){
					id[j]=id[j-1];
					--j;
				}
				id[j]=x;
				pairs+=i-j;
			}
			return pairs;
		}
		int m=l+(r-l)/2;
		long long ans=self(self,l,m)+self(self,m,r);
		if(!comp(a[id[m]],a[id[m-1]])) return ans;
		std::copy(id.begin()+l,id.begin()+m,left.begin());
		int i=0,j=m,k=l;
		while(i<m-l&&j<r){
			if(comp(a[id[j]],a[left[i]])){
				id[k++]=id[j++];
				ans+=m-l-i;
			} else
				id[k++]=left[i++];
		}
		std::copy(left.begin()+i,left.begin()+(m-l),id.begin()+k);
		return ans;
	};
	return solve(solve,0,int(a.size()));
}

template<class T>
int mex(const std::vector<T> &a){
	static_assert(std::is_integral_v<T>,"mex needs integers");
	std::vector<char> seen(a.size()+1);
	for(auto x:a)
		if(static_cast<__int128>(x)>=0&&static_cast<__int128>(x)<static_cast<__int128>(seen.size()))
			seen[static_cast<std::size_t>(x)]=true;
	return static_cast<int>(std::find(seen.begin(),seen.end(),false)-seen.begin());
}

template<class T>
std::map<T,int> freq_map(const std::vector<T> &a){
	std::map<T,int> f;
	for(const auto &x:a) ++f[x];
	return f;
}

template<class T>
std::optional<T> mode(const std::vector<T> &a){
	if constexpr(sort_detail::radix_key<T,std::less<>>){
		if(a.empty()) return std::nullopt;
		auto sorted=a;
		sort_detail::sort_values(sorted,std::less<>{});
		T best=sorted.front();
		int longest=1,length=1;
		for(std::size_t i=1;i<sorted.size();++i){
			length=sorted[i]==sorted[i-1]?length+1:1;
			if(length>longest){
				longest=length;
				best=sorted[i];
			}
		}
		return best;
	}
	std::optional<T> best;
	int count=0;
	for(auto &[x,c]:freq_map(a))
		if(c>count){
			best=x;
			count=c;
		}
	return best; // 并列取较小值
}

template<class T>
std::optional<T> majority_element(const std::vector<T> &a){
	if(a.empty()) return std::nullopt;
	std::size_t candidate=0;
	int balance=0;
	for(std::size_t i=0;i<a.size();++i){
		if(!balance) candidate=i;
		balance+=(a[candidate]==a[i]?1:-1);
	}
	if(std::count(a.begin(),a.end(),a[candidate])<=static_cast<std::ptrdiff_t>(a.size()/2)) return std::nullopt;
	return static_cast<T>(a[candidate]);
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
template<class Compare>
auto Sequence<T,Base>::inversions(Compare comp) const{
	return seq::inversions(a,comp);
}

template<class T,int Base>
int Sequence<T,Base>::mex() const{
	return seq::mex(a);
}

template<class T,int Base>
auto Sequence<T,Base>::mode() const{
	return seq::mode(a);
}

template<class T,int Base>
auto Sequence<T,Base>::majority_element() const{
	return seq::majority_element(a);
}

template<class T,int Base>
auto Sequence<T,Base>::freq_map() const{
	return seq::freq_map(a);
}

template<class T,int Base>
int Sequence<T,Base>::count_distinct() const{
	if constexpr(seq::sort_detail::radix_key<T,std::less<>>) return int(seq::unique_sorted(a).size());
	return int(freq_map().size());
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_WINDOW_HPP
#define OTOMACHI_SEQUENCE_WINDOW_HPP

// 单调栈、滑动窗口、最大子段和与直方图最大矩形。
// cp::Sequence<int> a{3,1,2}; auto pos=a.prev_smaller(); auto mn=a.sliding_min(2); // {-1,-1,1} 和 {1,1}
namespace cp::seq{
template<class T>
struct Subarray{
	Accum<T> sum;
	int l,r;
};

// 用同一个单调栈找四种最近邻。无解为 -1；strict=false 时等值也可作答案。
template<class T,class Better>
std::vector<int> nearest(const std::vector<T> &a,bool from_right,bool strict,Better better){
	int n=static_cast<int>(a.size());
	// 每个答案同时指向栈中下一项，省掉单独的栈。
	std::vector<int> ans(n,-1);
	int top=-1;
	for(int k=0;k<n;++k){
		int i=from_right?n-1-k:k;
		while(top!=-1&&(strict?!better(a[top],a[i]):better(a[i],a[top]))) top=ans[top];
		ans[i]=top;
		top=i;
	}
	return ans;
}

template<class T,class Better>
std::vector<T> sliding(const std::vector<T> &a,int k,Better better){
	if(k<=0) throw std::invalid_argument("window length must be positive");
	if(std::size_t(k)>a.size()) return {};
	std::vector<T> ans;
	ans.reserve(a.size()-k+1);
	std::vector<int> q(k);
	int head=0,tail=0,count=0;
	for(int i=0;i<static_cast<int>(a.size());++i){
		if(count&&q[head]<=i-k){
			if(++head==k) head=0;
			--count;
		}
		while(count){
			int last=tail?tail-1:k-1;
			if(better(a[q[last]],a[i])) break;
			tail=last;
			--count;
		}
		q[tail]=i;
		if(++tail==k) tail=0;
		++count;
		if(i>=k-1) ans.push_back(a[q[head]]);
	}
	return ans;
}

template<class T>
std::optional<Subarray<T>> max_subarray_sum(const std::vector<T> &a){
	if(a.empty()) return std::nullopt;
	using S=Accum<T>;
	S ending=a[0];
	int l=0;
	Subarray<T> best{ending,0,0};
	for(int i=1;i<static_cast<int>(a.size());++i){
		if(ending<S{}){
			ending=S(a[i]);
			l=i;
		} else
			ending=ending+S(a[i]);
		if(best.sum<ending) best={ending,l,i};
	}
	return best;
}

template<class T>
Accum<T> largest_rectangle(const std::vector<T> &a){
	using S=Accum<T>;
	S best{};
	std::vector<int> stack;
	int n=static_cast<int>(a.size());
	for(int i=0;i<=n;++i){
		if(i<n&&a[i]<T{}) throw std::invalid_argument("negative histogram height");
		while(!stack.empty()&&(i==n||!(a[stack.back()]<a[i]))){
			int p=stack.back();
			stack.pop_back();
			int left=stack.empty()?0:stack.back()+1;
			best=std::max(best,S(a[p])*S(i-left));
		}
		if(i<n) stack.push_back(i);
	}
	return best;
}
} // 命名空间 cp::seq

namespace cp{
template<class T,int Base>
auto Sequence<T,Base>::prev_smaller(bool strict) const{
	auto pos=seq::nearest(a,false,strict,std::less<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::next_smaller(bool strict) const{
	auto pos=seq::nearest(a,true,strict,std::less<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::prev_greater(bool strict) const{
	auto pos=seq::nearest(a,false,strict,std::greater<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::next_greater(bool strict) const{
	auto pos=seq::nearest(a,true,strict,std::greater<>{});
	shift_positions(pos);
	return pos;
}

template<class T,int Base>
auto Sequence<T,Base>::sliding_min(int k) const{
	return seq::sliding(a,k,std::less<>{});
}

template<class T,int Base>
auto Sequence<T,Base>::sliding_max(int k) const{
	return seq::sliding(a,k,std::greater<>{});
}

template<class T,int Base>
auto Sequence<T,Base>::max_subarray_sum() const{
	auto best=seq::max_subarray_sum(a);
	if(best){
		best->l+=Base;
		best->r+=Base;
	}
	return best;
}

template<class T,int Base>
auto Sequence<T,Base>::largest_rectangle() const{
	return seq::largest_rectangle(a);
}
} // 命名空间 cp

#endif

#ifndef OTOMACHI_SEQUENCE_STATS_WINDOW_HPP
#define OTOMACHI_SEQUENCE_STATS_WINDOW_HPP

// 兼容原有基础接口。只需某一组时，可直接包含对应的扩展。

#endif
