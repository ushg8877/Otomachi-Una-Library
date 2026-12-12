// 已内嵌 geometry/basic.hpp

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

#ifndef OTOMACHI_GEOMETRY_CALIPERS_CPP
#define OTOMACHI_GEOMETRY_CALIPERS_CPP

// 输入须是严格凸包，可直接传 convex(points) 的结果。
// 同时选 convex-hull.cpp 时，可写 auto h=a.convex_hull(); auto [i,j]=h.hull_diameter();
// 直径两端点为 h[i] 和 h[j]，下标属于凸包。空集返回 {-1,-1}。
// 两个卡壳函数均为 O(h)，支持顺时针、逆时针以及不超过两个点的凸包。
template<class T>
pair<int,int> hull_diameter(const vector<Point<T>> &h,int base=0){
	assert(base==0||base==1);
	int n=(int)h.size();
	if(!n) return {-1,-1};
	if(n==1) return {base,base};
	pair<int,int> ans{0,1};
	using Wide=typename Point<T>::calc;
	auto sq=[&](int u,int v){
		return dist2(Point<Wide>(h[u])-Point<Wide>(h[v]));
	};
	auto best=sq(0,1);
	auto relax=[&](int u,int v){
		auto d=sq(u,v);
		if(d>best) best=d,ans={u,v};
	};
	int k=1;
	for(int i=0;i<n&&n>2;++i){
		int j=suf(i,n);
		auto height=[&](int v){
			return area(h[i],h[j],h[v]);
		};
		auto current=height(k),next=height(suf(k,n));
		while(next>current){
			k=suf(k,n);
			current=next;
			next=height(suf(k,n));
		}
		relax(i,k);
		relax(j,k);
		if(next==current){
			relax(i,suf(k,n));
			relax(j,suf(k,n));
		}
	}
	return {ans.first+base,ans.second+base};
}

struct BoundingRectangle{
	long double area;
	array<Point<long double>,4> corners; // 沿矩形边界排列
};

// 最小面积外接矩形，空集返回 nullopt，点或线段的面积为零。
template<class T>
optional<BoundingRectangle> min_area_rectangle(const vector<Point<T>> &h){
	using P=Point<long double>;
	int n=(int)h.size();
	if(!n) return nullopt;
	if(n<=2) return BoundingRectangle{0,{P(h.front()),P(h.back()),P(h.back()),P(h.front())}};
	int orientation=cross(h[0],h[1],h[2])>0?1:-1;
	int right=0,left=0,top=0;
	BoundingRectangle best{numeric_limits<long double>::infinity(),{}};
	for(int i=0;i<n;++i){
		P origin(h[i]),e=P(h[suf(i,n)])-origin;
		e/=dist(e);
		P f(-e.y*orientation,e.x*orientation);
		auto support=[&](int &idx,P axis){
			auto delta=[&](int a,int b){
				return (P(h[b])-P(h[a]))^axis;
			};
			if(!i)
				for(int k=1;k<n;++k)
					if(delta(idx,k)>0) idx=k;
			// 平行于边时取最后一个极点，保证下一条边仍可单向移动。
			for(int steps=0;steps+1<n&&delta(idx,suf(idx,n))>=0;++steps) idx=suf(idx,n);
		};
		support(right,e);
		support(left,-e);
		support(top,f);
		long double lo=(P(h[left])-origin)^e,hi=(P(h[right])-origin)^e;
		long double height=(P(h[top])-origin)^f,a=(hi-lo)*height;
		if(a<best.area){
			P p=origin+e*lo,q=origin+e*hi;
			best={a,{p,q,q+f*height,p+f*height}};
		}
	}
	return best;
}

template<class T>
pair<int,int> PointSet<T>::hull_diameter() const{
	return ::hull_diameter(p,base);
}

template<class T>
optional<BoundingRectangle> PointSet<T>::min_area_rectangle() const{
	return ::min_area_rectangle(p);
}

#endif
