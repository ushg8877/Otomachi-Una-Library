#pragma once
#include "line.cpp"
#include "predicates.hpp"

template<class T=long long>
struct Segment{
	Point<T> a,b;
};

template<class T>
long double Point<T>::distance_to_segment(const Segment<T> &s) const{
	using P=Point<long double>;
	P v=P(s.b)-P(s.a),w=P(*this)-P(s.a);
	if(s.a==s.b) return dist(w);
	long double t=clamp((w^v)/(v^v),0.0L,1.0L);
	return dist(w-v*t);
}

template<class T>
long double distance_to_segment(Point<T> p,Segment<T> s){
	return p.distance_to_segment(s);
}

template<class T>
long double segment_distance(Segment<T> s,Segment<T> t){
	if(nonstrict_intersect(s.a,s.b,t.a,t.b)) return 0;
	return min({distance_to_segment(s.a,t),distance_to_segment(s.b,t),distance_to_segment(t.a,s),
	    distance_to_segment(t.b,s)});
}

// 闭线段交集。空、单点或按字典序排列的重叠段两端点。
template<class T>
vector<Point<double>> segment_intersection(Segment<T> s,Segment<T> t){
	if(strict_intersect(s.a,s.b,t.a,t.b)) return {*line_intersection(s.a,s.b,t.a,t.b)};
	vector<Point<T>> ends;
	for(auto p:{s.a,s.b,t.a,t.b})
		if(on_segment(p,s.a,s.b)&&on_segment(p,t.a,t.b)) ends.push_back(p);
	if(ends.empty()) return {};
	auto [l,r]=minmax_element(ends.begin(),ends.end());
	if(same(*l, *r)) return {Point<double>(*l)};
	return {Point<double>(*l),Point<double>(*r)};
}
