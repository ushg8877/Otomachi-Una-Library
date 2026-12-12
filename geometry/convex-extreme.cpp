#pragma once
#include "basic.hpp"

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/convex-extreme.cpp
//
////////////////////////////////////////////////////////////////
template<typename F>
int convex_min(int n,F val){
	assert(n>0);
	if(n==1) return 0;
	int l=0,r=n;
	auto vl=val(0);
	bool a=val(1)>=vl;
	if(a&&vl<=val(n-1)) return 0;
	while(l+1<r){
		int mid=l+(r-l)/2;
		auto v=val(mid),next=val(mid+1==n?0:mid+1);
		if(v<=next&&v<=val(mid-1)) return mid;
		bool b=next>=v;
		if(a!=b?a:(v>vl)==a){
			l=mid;
			vl=v;
			a=b;
		} else
			r=mid;
	}
	return r==n?0:r;
}

// 返回点积最大的顶点下标，O(log n)。凸包可顺时针或逆时针。
template<class T>
int support_index(const vector<Point<T>> &hull,const Point<T> &axis){
	return convex_min(int(hull.size()),[&](int i){return -(hull[i]^axis);});
}

// 要求顶点沿非空凸多边形边界排列，相邻三点不共线。
template<typename T>
auto min_cross(const vector<Point<T>> &a,Point<T> x){
	auto val=[&](int i){
		return a[i]*x;
	};
	return val(convex_min(a.size(),val));
}

// 兼容旧接口，此重载求 x*px+y*py 的最小值。
template<typename T>
long double min_cross(const vector<Point<T>> &a,long double x,long double y){
	auto val=[&](int i){
		return a[i].x*x+a[i].y*y;
	};
	return val(convex_min(a.size(),val));
}

// 要求非空严格凸包，axis 为查询方向。
template<class T>
int PointSet<T>::support_index(const Point<T> &axis) const{
	return ::support_index(p,axis);
}
