#ifndef OTOMACHI_SEQUENCE_LIS_CPP
#define OTOMACHI_SEQUENCE_LIS_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/sequence/lis.cpp
//
////////////////////////////////////////////////////////////////
// 最长上升子序列长度，strict=false 时允许相邻值相等，时间 O(n log n)。
template<class Seq,class Compare=less<>>
int lis_length(const Seq &a,bool strict=true,Compare comp={}){
	vector<typename Seq::value_type> d;
	for(const auto &x:a){
		if(d.empty()||(strict?comp(d.back(),x):!comp(x,d.back()))){
			d.push_back(x);
			continue;
		}
		// 已知末项不满足，二分时无需再次比较它。两侧用相同的剩余长度。
		size_t pos=0;
		for(size_t len=d.size();len>1;){
			size_t half=len/2;
			const auto &mid=d[pos+half-1];
			if(strict?comp(mid,x):!comp(x,mid)) pos+=half;
			len-=half;
		}
		d[pos]=x;
	}
	assert(d.size()<=INT_MAX);
	return d.size();
}

template<typename T>
int LIS(const vector<T> &a,bool strict=true){
	return lis_length(a,strict);
}

#endif
