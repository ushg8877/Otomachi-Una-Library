#ifndef OTOMACHI_STRING_LYNDON_CPP
#define OTOMACHI_STRING_LYNDON_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/lyndon.cpp
//
////////////////////////////////////////////////////////////////
// 默认首位空格占位，off=0 直接传原串。返回区间的两个端点都从 off 开始编号。
// 各因子按字典序不增，时间 O(n)，额外空间 O(1)。
vector<pair<int,int>> lyndon(string_view s,int off=1){
	assert((off==0||off==1)&&s.size()>=size_t(off)&&s.size()<INT_MAX);
	int n=(int)s.size()-1;
	vector<pair<int,int>> ans;
	for(int i=off;i<=n;){
		int j=i+1,k=i;
		while(j<=n&&(unsigned char)s[k]<=(unsigned char)s[j]){
			k=s[k]==s[j]?k+1:i;
			j++;
		}
		int p=j-k;
		// 周期串可能一次产生大量等长因子，整批分配输出空间。
		if((k-i)/p>64) ans.reserve(max(2*ans.size(),ans.size()+(k-i)/p+1));
		while(i<=k){
			ans.emplace_back(i,i+p-1);
			i+=p;
		}
	}
	return ans;
}

#endif
