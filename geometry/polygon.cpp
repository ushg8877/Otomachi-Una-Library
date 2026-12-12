#pragma once
#include "segment.hpp"

template<class T=long long>
struct Polygon{
	vector<Point<T>> p; // 简单多边形，按边界顺序给出，末尾无需重复首点。

	typename Point<T>::calc signed_area2() const{
		typename Point<T>::calc s=0;
		for(int i=1;i+1<(int)p.size();++i) s+=cross(p[0],p[i],p[i+1]);
		return s;
	}

	long double signed_area() const{return (long double)signed_area2()/2;}

	long double perimeter() const{
		long double s=0;
		for(int i=0;i<(int)p.size();++i)
			s+=dist(Point<long double>(p[i])-Point<long double>(p[suf(i,p.size())]));
		return s;
	}

	// 严格凸多边形上的 O(log n) 点定位。兼容顺、逆时针，边上返回 0。
	int locate_convex(const Point<T> &q) const{
		const int n=int(p.size());
		if(n<=2) return locate(q);
		const int sign=dir(p[0],p[1],p.back());
		assert(sign!=0);
		auto side=[&](int i){
			return sign*dir(p[0],p[i],q);
		};
		int first=side(1),last=side(n-1);
		if(!first) return on_segment(q,p[0],p[1])?0:-1;
		if(!last) return on_segment(q,p[0],p.back())?0:-1;
		if(first<0||last>0) return -1;
		int l=1,r=n-1;
		while(l+1<r){
			int mid=l+(r-l)/2;
			if(side(mid)>=0)
				l=mid;
			else
				r=mid;
		}
		return sign*dir(p[l],p[r],q);
	}

	// 任意简单多边形，外部 -1、边界 0、内部 1，O(n)。
	int locate(Point<T> q) const{
		bool inside=false;
		for(int i=0;i<(int)p.size();++i){
			const auto &a=p[i], &b=p[suf(i,p.size())];
			// 射线不经过这条边的纵坐标范围时，连叉积也不用算。
			using U=typename Point<T>::calc;
			if(sgn(U(q.y)-min(a.y,b.y))<0||sgn(U(q.y)-max(a.y,b.y))>0) continue;
			int side=dir(a,b,q);
			if(!side&&on_segment(q,a,b)) return 0;
			if((a.y>q.y)!=(b.y>q.y)&&(side>0)==(b.y>a.y)) inside=!inside;
		}
		return inside?1:-1;
	}
};
