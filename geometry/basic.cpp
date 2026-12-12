// 已内嵌 geometry/arg-sort.hpp geometry/predicates.hpp

#ifndef OTOMACHI_GEOMETRY_POINT_CPP
#define OTOMACHI_GEOMETRY_POINT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/point.cpp
//
////////////////////////////////////////////////////////////////
// 扩展 geometry/line.cpp
struct Line;
// 扩展 geometry/segment.hpp
template<class T>
struct Segment;
// 扩展结束

template<typename T=long long>
struct Point{
	using calc=conditional_t<is_integral_v<T>,conditional_t<(sizeof(T)<8),long long,__int128>,T>;
	T x,y;

	Point(T x=0,T y=0):x(x),y(y){}

	template<typename U>
	explicit Point(const Point<U> &p):x(p.x),y(p.y){}

	friend istream &operator>>(istream &i,Point &p){return i>>p.x>>p.y;}

	friend ostream &operator<<(ostream &o,const Point &p){return o<<p.x<<' '<<p.y;}

	void output(string s="") const{cerr<<"Point "<<s<<": ("<<x<<","<<y<<")"<<endl;}

	long double arg() const{return atan2l((long double)y,(long double)x);}

	calc dot(const Point &b) const{return *this^b;}

	calc cross(const Point &b) const{return *this*b;}

	calc norm2() const{return dot(*this);}

	long double norm() const{
		// 常规整数坐标转为长双精度后平方不会溢出。浮点坐标保留缩放保护。
		if constexpr(is_integral_v<T>)
			return sqrtl((long double)x*x+(long double)y*y);
		else
			return hypotl(x,y);
	}

	Point<long double> rotate(long double angle) const{
		long double c=cosl(angle),s=sinl(angle);
		return {x*c-y*s,x*s+y*c};
	}

	// 包括浮点数在内均精确比较，带误差判等用 same(a,b)。
	friend bool operator==(const Point &a,const Point &b){return a.x==b.x&&a.y==b.y;}

	friend bool operator!=(const Point &a,const Point &b){return !(a==b);}

	friend bool operator<(const Point &a,const Point &b){return a.x!=b.x?a.x<b.x:a.y<b.y;}

	Point operator-() const{return {-x,-y};}

	friend Point operator+(Point a,const Point &b){return a+=b;}

	friend Point operator-(Point a,const Point &b){return a-=b;}

	friend Point operator*(Point a,T b){return a*=b;}

	friend Point operator*(T b,Point a){return a*=b;}

	friend Point operator/(Point a,T b){return a/=b;}

	Point &operator+=(const Point &b){
		x+=b.x;
		y+=b.y;
		return *this;
	}

	Point &operator-=(const Point &b){
		x-=b.x;
		y-=b.y;
		return *this;
	}

	Point &operator*=(T b){
		x*=b;
		y*=b;
		return *this;
	}

	Point &operator/=(T b){
		assert(b!=0);
		x/=b;
		y/=b;
		return *this;
	}

	// 依次为叉积和点积。
	friend calc operator*(const Point &a,const Point &b){return (calc)a.x*b.y-(calc)a.y*b.x;}

	friend calc operator^(const Point &a,const Point &b){return (calc)a.x*b.x+(calc)a.y*b.y;}

	// 扩展 geometry/line.cpp
	long double distance_to_line(const Line &l) const;
	// 扩展 geometry/segment.hpp
	long double distance_to_segment(const Segment<T> &s) const;
	// 扩展结束
};

// 坐标和缩放结果须在 T 范围内，叉积和点积须在 calc 范围内。

template<class T=long long>
using Vec=Point<T>;

// 将向量 v 绕原点逆时针旋转 angle 弧度。
template<class T>
Point<long double> rotate_vec(Point<T> v,long double angle){
	return v.rotate(angle);
}

#endif

#ifndef OTOMACHI_GEOMETRY_BASIC_HPP
#define OTOMACHI_GEOMETRY_BASIC_HPP

// PointSet(points,base=0) 和 read(n,base) 的编号从 base 开始，坐标不做偏移。
// auto a=PointSet<int>::read(n); PointSet<int> b{{0,0},{3,4}};
// a.p 紧凑存放原点集，不补空位。a[i] 及返回下标均使用所选编号。

// 扩展 geometry/calipers.cpp
struct BoundingRectangle;
// 扩展 geometry/circle.cpp
struct Circle;
// 扩展结束

template<class T=long long>
struct PointSet{
	vector<Point<T>> p;
	int base=0;

	PointSet()=default;
	PointSet(initializer_list<Point<T>> points,int first=0):p(points),base(first){
		assert(base==0||base==1);
	}
	explicit PointSet(vector<Point<T>> points,int first=0):p(move(points)),base(first){
		assert(base==0||base==1);
	}

	static PointSet read(int n,int first=0,istream &in=cin){
		assert(n>=0&&(first==0||first==1));
		PointSet a;
		a.base=first;
		a.p.resize(n);
		for(auto &x:a.p) in>>x;
		return a;
	}

	static PointSet read(int n,istream &in){return read(n,0,in);}

	int size() const{return int(p.size());}
	Point<T> &operator[](int i){return p[i-base];}
	const Point<T> &operator[](int i) const{return p[i-base];}

	// 扩展 geometry/arg-sort.hpp
	vector<int> arg_sort() const;
	// 扩展 geometry/closest-pair.cpp
	pair<int,int> closest_pair() const;
	// 扩展 geometry/convex-hull.cpp
	PointSet convex_hull(bool clockwise=false) const &;
	PointSet convex_hull(bool clockwise=false) &&;
	// 扩展 geometry/calipers.cpp
	pair<int,int> hull_diameter() const;
	optional<BoundingRectangle> min_area_rectangle() const;
	// 扩展 geometry/convex-extreme.cpp
	int support_index(const Point<T> &axis) const;
	// 扩展 geometry/circle.cpp
	optional<Circle> min_enclosing_circle(uint64_t seed=chrono::steady_clock::now().time_since_epoch().count()) const;
	// 扩展结束
};

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/basic.hpp
//
////////////////////////////////////////////////////////////////
// 浮点判定使用误差 dx，排序时仍按精确值比较。
const long double pi=acosl(-1),dx=1e-9;

template<typename T>
int sgn(T x){
	if constexpr(is_floating_point_v<T>)
		return (x>dx)-(x<-dx);
	else
		return (x>0)-(x<0);
}

template<typename T>
bool same(const Point<T> &a,const Point<T> &b){
	if constexpr(is_floating_point_v<T>)
		return sgn(a.x-b.x)==0&&sgn(a.y-b.y)==0;
	else
		return a==b;
}

template<typename T>
int sgn(const Point<T> &p){
	return p.y<0?-1:p.y>0||p.x<0?1:0;
}

// 严格极角序，须排除零向量。
template<typename T>
bool cmp(const Point<T> &a,const Point<T> &b){
	if(sgn(a)!=sgn(b)) return sgn(a)<sgn(b);
	return a*b>0;
}

template<typename T>
auto cross(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	using U=typename Point<T>::calc;
	return ((U)b.x-a.x)*((U)c.y-a.y)-((U)b.y-a.y)*((U)c.x-a.x);
}

// 三角形面积的两倍，取非负值。
template<typename T>
auto area(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	auto s=cross(a,b,c);
	return s<0?-s:s;
}

template<typename T>
long double dist(const Point<T> &a){
	return a.norm();
}

template<typename T>
auto dist2(const Point<T> &a){
	return a^a;
}

// 逆时针返回 1，顺时针返回 -1，共线返回 0。
template<typename T>
int dir(const Point<T> &a,const Point<T> &b,const Point<T> &c){
	return sgn(cross(a,b,c));
}

inline int suf(int x,int n,int base=0){return x-base==n-1?base:x+1;}

inline int pre(int x,int n,int base=0){return x==base?n-1+base:x-1;}

#endif

#ifndef OTOMACHI_GEOMETRY_ARG_SORT_HPP
#define OTOMACHI_GEOMETRY_ARG_SORT_HPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/arg-sort.hpp
//
////////////////////////////////////////////////////////////////
// 返回极角的稳定排序下标，角度范围 (-pi,pi]。零向量放在最前面。
template<class T>
vector<int> arg_sort(const vector<Point<T>> &points,int base=0){
	assert(base==0||base==1);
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
	if(base)
		for(int &i:order) ++i;
	return order;
}

template<class T>
vector<int> PointSet<T>::arg_sort() const{
	return ::arg_sort(p,base);
}

#endif

#ifndef OTOMACHI_GEOMETRY_PREDICATES_HPP
#define OTOMACHI_GEOMETRY_PREDICATES_HPP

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

#endif

#ifndef OTOMACHI_GEOMETRY_BASIC_CPP
#define OTOMACHI_GEOMETRY_BASIC_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/basic.cpp
//
////////////////////////////////////////////////////////////////
// 兼容原有入口，包含点、极角排序及相交判定。精简入口见 basic.hpp。

#endif
