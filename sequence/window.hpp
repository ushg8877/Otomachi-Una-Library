#pragma once
#include "basic.hpp"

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
template<class T>
auto Sequence<T>::prev_smaller(bool strict) const{
	return seq::nearest(a,false,strict,std::less<>{});
}

template<class T>
auto Sequence<T>::next_smaller(bool strict) const{
	return seq::nearest(a,true,strict,std::less<>{});
}

template<class T>
auto Sequence<T>::prev_greater(bool strict) const{
	return seq::nearest(a,false,strict,std::greater<>{});
}

template<class T>
auto Sequence<T>::next_greater(bool strict) const{
	return seq::nearest(a,true,strict,std::greater<>{});
}

template<class T>
auto Sequence<T>::sliding_min(int k) const{
	return seq::sliding(a,k,std::less<>{});
}

template<class T>
auto Sequence<T>::sliding_max(int k) const{
	return seq::sliding(a,k,std::greater<>{});
}

template<class T>
auto Sequence<T>::max_subarray_sum() const{
	return seq::max_subarray_sum(a);
}

template<class T>
auto Sequence<T>::largest_rectangle() const{
	return seq::largest_rectangle(a);
}
} // 命名空间 cp
