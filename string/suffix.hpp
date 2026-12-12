#pragma once
#include "basic.hpp"

namespace cp::seq{
class SuffixLCP{
	std::vector<int> rank_;
	std::vector<std::vector<int>> table_;

public:
	SuffixLCP(const std::vector<int> &rank,const std::vector<int> &height):rank_(rank){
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
	std::vector<int> sa,rank,height;

	// 按需建 height 的 RMQ，O(n log n) 时间与空间，随后 query(i,j) 精确 O(1)。
	SuffixLCP lcp_index() const{return SuffixLCP(rank,height);}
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
SuffixData make_suffix_array(const S &s,Sort sort_indices){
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
	return out;
}

template<class S>
SuffixData suffix_array(const S &s){
	return make_suffix_array(s,[](const auto &v){
		std::vector<int> order(v.size());
		std::iota(order.begin(),order.end(),0);
		std::sort(order.begin(),order.end(),[&](int i,int j){return v[i]<v[j];});
		return order;
	});
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::suffix_array() const{return seq::suffix_array(s);}
} // 命名空间 cp
