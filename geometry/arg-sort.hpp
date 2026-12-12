#pragma once
#include "basic.hpp"

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/arg-sort.hpp
//
////////////////////////////////////////////////////////////////
// 返回极角的稳定排序下标，角度范围 (-pi,pi]。零向量放在最前面。
template<class T>
vector<int> arg_sort(const vector<Point<T>> &points){
	// 先按半平面稳定分桶，零向量单独置前。桶内只需比较叉积。
	array<int,4> count{};
	auto bucket=[](const Point<T> &p){
		return p==Point<T>()?0:sgn(p)+2;
	};
	for(const auto &p:points) ++count[bucket(p)];
	partial_sum(count.begin(),count.end(),count.begin());
	vector<int> order(points.size());
	for(int i=int(points.size())-1;i>=0;--i) order[--count[bucket(points[i])]]=i;
	auto before=[&](int i,int j){
		return points[i]*points[j]>0;
	};
	stable_sort(order.begin()+count[1],order.begin()+count[2],before);
	stable_sort(order.begin()+count[3],order.end(),before);
	return order;
}

template<class T>
vector<int> PointSet<T>::arg_sort() const{
	return ::arg_sort(p);
}
