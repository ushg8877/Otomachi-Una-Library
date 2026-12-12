#pragma once
#include "basic.hpp"

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/convex-hull.cpp
//
////////////////////////////////////////////////////////////////
// 凸多边形面积的两倍，顶点顺逆时针均可。
template<typename T>
auto convec_area(const vector<Point<T>> &a){
	typename Point<T>::calc s=0;
	for(int i=1;i+1<(int)a.size();i++) s+=cross(a[0],a[i],a[i+1]);
	return s<0?-s:s;
}

// 按顺时针返回凸包，首尾不重复，删去共线的中间点。
template<typename T>
vector<Point<T>> convex(vector<Point<T>> a){
	if(!is_sorted(a.begin(),a.end())) sort(a.begin(),a.end());
	if(a.size()<=2){
		if(a.size()==2&&a[0]==a[1]) a.pop_back();
		return a;
	}
	if(a.front()==a.back()) return {a.front()};
	vector<Point<T>> b;
	b.reserve(a.size()+1);
	int s=0,t=0;
	int n=a.size();
	for(int k=0;k<2;k++,s=t){
		for(int i=0;i<n;i++){
			const auto &p=a[k?n-1-i:i];
			// 排序后重复点相邻，在扫描时跳过，避免单独压缩整个数组。
			if(t>s&&b.back()==p) continue;
			while(t>=s+2&&dir(b[t-2],b[t-1],p)>=0) t--,b.pop_back();
			b.push_back(p);
			t++;
		}
		b.pop_back();
		t--;
	}
	return b;
}

// 默认返回逆时针凸包。旧接口 convex(a) 仍为顺时针。共线时只保留两端点。
template<class T>
vector<Point<T>> convex_hull(vector<Point<T>> a,bool clockwise=false){
	auto h=convex(move(a));
	if(!clockwise&&h.size()>2) reverse(h.begin()+1,h.end());
	return h;
}

// 左值保留原始顺序。原点集不再使用时，可写 move(a).convex_hull() 复用排序空间。
template<class T>
PointSet<T> PointSet<T>::convex_hull(bool clockwise) const&{
	return PointSet{::convex_hull(p,clockwise)};
}

template<class T>
PointSet<T> PointSet<T>::convex_hull(bool clockwise)&&{
	return PointSet{::convex_hull(move(p),clockwise)};
}
