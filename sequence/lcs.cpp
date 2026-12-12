#ifndef OTOMACHI_SEQUENCE_LCS_CPP
#define OTOMACHI_SEQUENCE_LCS_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/sequence/lcs.cpp
//
////////////////////////////////////////////////////////////////
// 设 m 为较短串长度。字节串用位运算，时间 O(n*ceil(m/64))，普通序列用 O(n*m) 动态规划。
template<typename Seq,typename Other=Seq>
int LCS(const Seq &a,const Other &b){
	if(a.size()<b.size()) return LCS(b,a);
	assert(b.size()<=INT_MAX);
	size_t l=0,n=a.size(),m=b.size();
	while(l<m&&a[l]==b[l]) l++;
	while(l<m&&a[n-1]==b[m-1]){
		n--;
		m--;
	}
	int ans=l+(b.size()-m);
	if(l==m) return ans;
	using T=decay_t<decltype(b[0])>;
	if constexpr(is_same_v<T,decay_t<decltype(a[0])>> &&
	             (is_same_v<T,char>||is_same_v<T,unsigned char>||is_same_v<T,signed char>)){
		if(m-l>=64){
			using ull=unsigned long long;
			size_t w=(m-l+63)/64;
			vector<ull> mask[256],d(w);
			for(size_t j=l;j<m;j++){
				auto &v=mask[(unsigned char)b[j]];
				if(v.empty()) v.resize(w);
				v[(j-l)/64]|=1ULL<<((j-l)%64);
			}
			// 第 j 位为 1 表示这一行的最长公共子序列长度在第 j 列增加。
			for(size_t i=l;i<n;i++){
				const auto &v=mask[(unsigned char)a[i]];
				if(v.empty()) continue;
				ull carry=1,borrow=0;
				for(size_t j=0;j<w;j++){
					ull old=d[j],x=old|v[j],y=(old<<1)|carry;
					// 无符号宽减法的最高位就是传给下一字的借位。
					__uint128_t delta=__uint128_t(x)-y-borrow;
					d[j]=x&~ull(delta);
					carry=old>>63;
					borrow=ull(delta>>127);
				}
			}
			for(ull x:d) ans+=__builtin_popcountll(x);
			return ans;
		}
	}
	vector<int> d(m-l+1);
	for(size_t i=l;i<n;i++){
		int pre=0;
		for(size_t j=0;j<m-l;j++){
			int old=d[j+1];
			if(a[i]==b[l+j])
				d[j+1]=pre+1;
			else
				d[j+1]=max(old,d[j]);
			pre=old;
		}
	}
	return ans+d.back();
}

#endif
