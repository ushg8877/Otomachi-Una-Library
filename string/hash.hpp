#pragma once
#include "basic.hpp"

namespace cp::seq{
class DoubleHash{
	static constexpr std::array<unsigned,2> mods{1000000007,1000000009};
	static constexpr unsigned base=911382323;
	using Pair=std::array<unsigned,2>;
	std::vector<Pair> p_,h_;

public:
	template<class S,class Encode>
	DoubleHash(const S &s,Encode encode):p_(s.size()+1),h_(s.size()+1){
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
		assert(0<=i&&i<=size()&&0<=j&&j<=other.size());
		int lo=0,hi=std::min(size()-i,other.size()-j);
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
DoubleHash rolling_hash(const S &s,Encode encode={}){
	return DoubleHash(s,encode);
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::rolling_hash() const{return seq::rolling_hash(s);}
} // 命名空间 cp
