#pragma once
#include "basic.hpp"

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/triangle-center.cpp
//
////////////////////////////////////////////////////////////////
// 重心。先提升坐标类型再求和，支持整数与浮点输入。
template<class T>
Point<long double> centroid(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	using P=Point<long double>;
	return (P(a)+P(b)+P(c))/3;
}

// 求三角形外心，要求三点不共线。
template<typename T>
Point<long double> circumcenter(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	using P=Point<long double>;
	P p(a),u=P(b)-p,v=P(c)-p;
	long double s=u*v;
	if constexpr(is_integral_v<T>) s=cross(a,b,c);
	assert(s!=0);
	P h=P(v.y-u.y,u.x-v.x)*((u^v)/s);
	return p+(u+v-h)/2;
}

// 求三角形垂心，要求三点不共线。
template<typename T>
Point<long double> orthocenter(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	using P=Point<long double>;
	P p(a),u=P(b)-p,v=P(c)-p;
	long double s=u*v;
	if constexpr(is_integral_v<T>) s=cross(a,b,c);
	assert(s!=0);
	return p+P(v.y-u.y,u.x-v.x)*((u^v)/s);
}

// 求三角形内心，要求三点不共线。
template<typename T>
Point<long double> incenter(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	using P=Point<long double>;
	P p(a),u=P(b)-p,v=P(c)-p;
	if constexpr(is_integral_v<T>)
		assert(cross(a,b,c)!=0);
	else
		assert(u*v!=0);
	long double x=dist(v),y=dist(u),s=x+y+dist(v-u);
	return p+u*(x/s)+v*(y/s);
}
