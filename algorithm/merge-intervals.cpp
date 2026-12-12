#ifndef OTOMACHI_ALGORITHM_MERGE_INTERVALS_CPP
#define OTOMACHI_ALGORITHM_MERGE_INTERVALS_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/algorithm/merge-intervals.cpp
//
////////////////////////////////////////////////////////////////
// 将闭区间按左端点排序后合并，时间 O(n log n)。
// [1,2] 和 [2,3] 合并，[1,2] 和 [3,4] 保持分开。
// 可传入自定义的分隔条件，处理半开区间或相邻整数区间。
template<typename T,class Gap=less<>>
vector<pair<T,T>> merge_intervals(vector<pair<T,T>> a,Gap gap={}){
	if(!is_sorted(a.begin(),a.end())) sort(a.begin(),a.end());
	size_t n=0;
	for(const auto &[l,r]:a){
		assert(l<=r);
		if(!n||gap(a[n-1].second,l)){
			if(&a[n].first!=&l) a[n]={l,r};
			++n;
		} else if(a[n-1].second<r)
			a[n-1].second=r;
	}
	a.resize(n);
	return a;
}

#endif
