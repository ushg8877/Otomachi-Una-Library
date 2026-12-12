#ifndef OTOMACHI_SEQUENCE_MAX_SUBARRAY_CPP
#define OTOMACHI_SEQUENCE_MAX_SUBARRAY_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/sequence/max-subarray.cpp
//
////////////////////////////////////////////////////////////////
// 非空连续子段的最大和，时间 O(n)。
// 元素为 int 或 ll 时，答案须在 ll 范围内。
// max_subarray<long long,__int128>(a) 可按需指定累加类型。
template<class T,class U=common_type_t<ll,T>>
U max_subarray(const vector<T> &a){
	assert(!a.empty());
	U s=a[0],ans=s;
	for(size_t i=1;i<a.size();i++){
		s=max(U{},s)+U(a[i]);
		ans=max(ans,s);
	}
	return ans;
}

#endif
