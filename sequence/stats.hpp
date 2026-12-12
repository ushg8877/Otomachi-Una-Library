#pragma once
#include "basic.hpp"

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
template<class T>
template<class Compare>
auto Sequence<T>::inversions(Compare comp) const{
	return seq::inversions(a,comp);
}

template<class T>
int Sequence<T>::mex() const{
	return seq::mex(a);
}

template<class T>
auto Sequence<T>::mode() const{
	return seq::mode(a);
}

template<class T>
auto Sequence<T>::majority_element() const{
	return seq::majority_element(a);
}

template<class T>
auto Sequence<T>::freq_map() const{
	return seq::freq_map(a);
}

template<class T>
int Sequence<T>::count_distinct() const{
	if constexpr(seq::sort_detail::radix_key<T,std::less<>>) return int(seq::unique_sorted(a).size());
	return int(freq_map().size());
}
} // 命名空间 cp
