#pragma once
#include "basic.hpp"

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/predicates.hpp
//
////////////////////////////////////////////////////////////////
template<typename T>
bool on_segment(const Point<T> &x,const Point<T> &a,const Point<T> &b){
	using U=typename Point<T>::calc;
	if(dir(a,b,x)) return false;
	return sgn((U)x.x-min(a.x,b.x))>=0&&sgn((U)x.x-max(a.x,b.x))<=0&&sgn((U)x.y-min(a.y,b.y))>=0 &&
	       sgn((U)x.y-max(a.y,b.y))<=0;
}

template<typename T>
bool strict_intersect(const Point<T> &a,const Point<T> &b,const Point<T> &c,const Point<T> &d){
	return dir(a,c,d)*dir(b,c,d)==-1&&dir(c,a,b)*dir(d,a,b)==-1;
}

template<typename T>
bool nonstrict_intersect(const Point<T> &a,const Point<T> &b,const Point<T> &c,const Point<T> &d){
	int ac=dir(a,b,c),ad=dir(a,b,d);
	if(ac*ad>0) return false;
	int ca=dir(c,d,a),cb=dir(c,d,b);
	if(ca*cb>0) return false;
	if(ac*ad<0&&ca*cb<0) return true;
	return (!ac&&on_segment(c,a,b))||(!ad&&on_segment(d,a,b))||(!ca&&on_segment(a,c,d))||
	       (!cb&&on_segment(b,c,d));
}

// 判断两条所在直线是否平行且不重合。
template<typename T>
bool parallel(const Point<T> &a,const Point<T> &b,const Point<T> &c,const Point<T> &d){
	using P=Point<typename Point<T>::calc>;
	P u=P(b)-P(a),v=P(d)-P(c);
	assert(u!=P()&&v!=P());
	return !sgn(u*v)&&dir(a,b,c)!=0;
}

// 射线含端点，方向为零时视为单点。
template<typename T>
bool ray_intersect(const Point<T> &a,const Point<T> &b,const Point<T> &c,const Point<T> &d){
	using P=Point<typename Point<T>::calc>;
	P u=P(b)-P(a),v=P(d)-P(c),w=P(c)-P(a);
	if(same(u,P())) return same(v,P())?same(a,c):(!sgn(w*v)&&sgn((-w)^v)>=0);
	if(same(v,P())) return !sgn(w*u)&&sgn(w^u)>=0;
	auto s=u*v;
	if(!sgn(s)) return !sgn(w*u)&&(sgn(u^v)>0||sgn(w^u)>=0);
	return sgn(w*v)*sgn(s)>=0&&sgn(w*u)*sgn(s)>=0;
}

template<typename T>
bool in_triangle(const Point<T> &p,const Point<T> &a,const Point<T> &b,const Point<T> &c){
	int s=dir(a,b,c);
	if(!s) return on_segment(p,a,b)||on_segment(p,b,c)||on_segment(p,c,a);
	return dir(a,b,p)*s>=0&&dir(b,c,p)*s>=0&&dir(c,a,p)*s>=0;
}
