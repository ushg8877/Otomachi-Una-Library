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
