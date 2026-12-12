#ifndef OTOMACHI_STRING_MANACHER_CPP
#define OTOMACHI_STRING_MANACHER_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/manacher.cpp
//
////////////////////////////////////////////////////////////////
struct Manacher{
	int n=0,first=1;
	vector<int> d1,d2;

	void set(){
		n=0;
		d1.clear();
		d2.clear();
	}

	// build(s,0) 直接使用原串。默认首位空格占位，n 为末尾下标，时间和空间均为 O(n)。
	// 奇回文区间为 [i-d1[i]+1,i+d1[i]-1]，偶回文区间为 [i-d2[i],i+d2[i]-1]。
	void build(string_view s,int off=1){
		assert((off==0||off==1)&&s.size()>=size_t(off)&&s.size()<INT_MAX/2);
		first=off;
		n=(int)s.size()-1;
		d1.assign(n+1,0);
		d2.assign(n+1,0);
		for(int i=first,l=first,r=first-1;i<=n;i++){
			int k=1;
			if(i<=r){
				int known=d1[l+r-i];
				if(known<=r-i){
					d1[i]=known;
					continue;
				}
				k=r-i+1;
			}
			while(i-k>=first&&i+k<=n&&s[i-k]==s[i+k]) k++;
			d1[i]=k--;
			if(i+k>r) l=i-k,r=i+k;
		}
		for(int i=first,l=first,r=first-1;i<=n;i++){
			int k=0;
			if(i<=r){
				int known=d2[l+r-i+1];
				if(known<=r-i){
					d2[i]=known;
					continue;
				}
				k=r-i+1;
			}
			while(i-k-1>=first&&i+k<=n&&s[i-k-1]==s[i+k]) k++;
			d2[i]=k;
			if(i+k-1>r) l=i-k,r=i+k-1;
		}
	}

	// 在 O(1) 时间内判断非空闭区间 [l,r] 是否回文。
	bool ask(int l,int r) const{
		assert(first<=l&&l<=r&&r<=n);
		int k=r-l+1;
		return k&1?d1[(l+r)/2]>=k/2+1:d2[(l+r+1)/2]>=k/2;
	}
};

#endif
