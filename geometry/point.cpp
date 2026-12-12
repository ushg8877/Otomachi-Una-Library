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
