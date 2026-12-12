// 已内嵌 geometry/line.cpp geometry/triangle-center.cpp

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

#ifndef OTOMACHI_GEOMETRY_LINE_CPP
#define OTOMACHI_GEOMETRY_LINE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/line.cpp
//
////////////////////////////////////////////////////////////////
// 直线从 a 指向 b，保留含边界的左半平面。
struct Line{
	Point<double> p,v;
	long double len;
	Line()=default;

	Line(Point<double> a,Point<double> b):p(a),v(b-a){
		len=dist(v);
		assert(len>0&&isfinite(len));
	}

	long double det(const Line &b) const{return (long double)v.x*b.v.y-(long double)v.y*b.v.x;}

	template<typename T>
	long double side(const Point<T> &a) const{
		return ((long double)v.x*((long double)a.y-p.y)-(long double)v.y*((long double)a.x-p.x))/len;
	}

	template<typename T>
	bool out(const Point<T> &a) const{
		return side(a)<-dx;
	}

	// 投影与镜像，方向向量不必归一化。
	template<class T>
	Point<long double> project(const Point<T> &a) const{
		using P=Point<long double>;
		P d(v),origin(p);
		return origin+d*(((P(a)-origin)^d)/(d^d));
	}

	template<class T>
	Point<long double> reflect(const Point<T> &a) const{
		return project(a)*2-Point<long double>(a);
	}

	// 内部求交，要求方向不平行。
	Point<long double> intersect_with_det(const Line &b,long double s) const{
		assert(s!=0);
		Point<long double> u(v),w=Point<long double>(b.p)-Point<long double>(p);
		return Point<long double>(p)+u*((w*Point<long double>(b.v))/s);
	}

	Point<long double> intersect(const Line &b) const{return intersect_with_det(b,det(b));}

	friend bool operator<(const Line &a,const Line &b){
		if(sgn(a.v)!=sgn(b.v)) return sgn(a.v)<sgn(b.v);
		return a.det(b)>0;
	}
};

// 求唯一交点，平行或重合时返回 nullopt。
inline optional<Point<double>> line_intersection(const Line &a,const Line &b){
	auto d=a.det(b);
	if(!d) return nullopt;
	return Point<double>(a.intersect_with_det(b,d));
}

template<typename T>
optional<Point<double>> line_intersection(const Point<T> &a,const Point<T> &b,const Point<T> &c,const Point<T> &d){
	assert(a!=b&&c!=d);
	if constexpr(is_floating_point_v<T>){
		using P=Point<long double>;
		P p(a),q(c);
		P u=P(b)-p,v=P(d)-q;
		assert(u!=P()&&v!=P()&&isfinite(u.x)&&isfinite(u.y)&&isfinite(v.x)&&isfinite(v.y));
		auto s=u*v;
		if(!s) return nullopt;
		return Point<double>(p+u*(((q-p)*v)/s));
	} else{
		using P=Point<typename Point<T>::calc>;
		P u=P(b)-P(a),v=P(d)-P(c),w=P(c)-P(a);
		auto s=u*v;
		if(!s) return nullopt;
		long double t=(long double)(w*v)/(long double)s;
		return Point<double>((long double)a.x+(long double)u.x*t,(long double)a.y+(long double)u.y*t);
	}
}

template<class T>
long double Point<T>::distance_to_line(const Line &l) const{
	return abs(l.side(*this));
}

template<class T>
long double distance_to_line(const Point<T> &p,const Line &l){
	return p.distance_to_line(l);
}

// 两端点须在转换为 Point<double> 后仍互异。
template<class T>
Line perpendicular_bisector(Point<T> a,Point<T> b){
	Point<double> x(a),y(b);
	assert(x!=y);
	Point<double> mid=x+(y-x)/2.0;
	Line result;
	result.p=mid;
	result.v={x.y-y.y,y.x-x.x};
	result.len=dist(result.v);
	return result;
}

#endif

#ifndef OTOMACHI_GEOMETRY_TRIANGLE_CENTER_CPP
#define OTOMACHI_GEOMETRY_TRIANGLE_CENTER_CPP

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

#endif

#ifndef OTOMACHI_GEOMETRY_CIRCLE_CPP
#define OTOMACHI_GEOMETRY_CIRCLE_CPP

// 半径非负，eps 为长度容差 dx。
struct Circle{
	using P=Point<long double>;
	P o;
	long double r;

	bool contains(P p) const{
		long double bound=r+dx;
		if(bound<0) return false;
		P delta=p-o;
		long double d2=delta^delta,limit=bound*bound;
		// 临界值或平方溢出时沿用原来的距离判定。
		if(abs(d2-limit)<=8*numeric_limits<long double>::epsilon()*limit||!isfinite(limit))
			return dist(delta)<=bound;
		return d2<limit;
	}

	// 两圆交集面积，包含相离、内含、相切和零半径情形。
	long double overlap_area(const Circle &c) const{
		long double d=dist(c.o-o);
		if(d>=r+c.r) return 0;
		if(d<=abs(r-c.r)) return pi*min(r,c.r)*min(r,c.r);
		auto cap=[&](long double a,long double b){
			long double cosine=(d*d+(a-b)*(a+b))/(2*d*a);
			long double angle=acosl(clamp(cosine,-1.0L,1.0L));
			return a*a*(angle-sinl(2*angle)/2);
		};
		return cap(r,c.r)+cap(c.r,r);
	}

	// 与整条直线相交，返回 0/1/2 个交点。
	vector<P> intersect(const Line &l) const{
		P unit=P(l.v)/l.len,normal(-unit.y,unit.x);
		long double s=l.side(o),d=abs(s);
		if(d>r+dx) return {};
		P foot=o-normal*s;
		if(d>=r-dx) return {foot};
		P off=unit*sqrtl(max(0.0L,(r-d)*(r+d)));
		return {foot-off,foot+off};
	}

	// 重合的正半径圆返回 nullopt，其他情况返回所有交点。
	optional<vector<P>> intersect(const Circle &c) const{
		P v=c.o-o;
		long double d=dist(v);
		if(d<=dx){
			if(abs(r-c.r)>dx) return vector<P>{};
			if(r==0&&c.r==0) return vector<P>{o};
			return nullopt;
		}
		long double sum=r+c.r,diff=r-c.r;
		if(d>sum+dx||d<abs(diff)-dx) return vector<P>{};
		P e=v/d;
		long double t=(d+(diff/d)*sum)/2;
		P foot=o+e*t;
		if(d>=sum-dx||d<=abs(diff)+dx) return vector<P>{foot};
		long double h=sqrtl(max(0.0L,(r-t)*(r+t)));
		P off(-e.y*h,e.x*h);
		return vector<P>{foot-off,foot+off};
	}

	struct Tangent{
		P a,b,dir;
	}; // 两圆切点与单位方向；切点重合时仍能确定直线。

	// inner=false 求外公切线，inner=true 求内公切线。无穷多条时返回 nullopt。
	optional<vector<Tangent>> tangents(const Circle &c,bool inner=false) const{
		P v=c.o-o;
		long double d=dist(v),r2=inner?-c.r:c.r,gap=r-r2;
		if(d<=dx){
			if(abs(gap)<=dx) return nullopt;
			return vector<Tangent>{};
		}
		if(abs(gap)>d+dx) return vector<Tangent>{};
		P e=v/d,f(-e.y,e.x);
		long double cos_a=clamp(gap/d,-1.0L,1.0L);
		long double sin_a=sqrtl(max(0.0L,(1-cos_a)*(1+cos_a)));
		vector<Tangent> out;
		for(int sign:{-1,1}){
			P normal=e*cos_a+f*(sign*sin_a);
			out.push_back({o+normal*r,c.o+normal*r2,{-normal.y,normal.x}});
			if(abs(gap)>=d-dx||(r==0&&c.r==0)) break;
		}
		return out;
	}

	// 从 p 引切线。p 在圆内无解，在圆上有一条，圆外有两条。
	optional<vector<Tangent>> tangents(P p) const{return tangents(Circle{p,0});}
};

// 随机增量最小覆盖圆，期望 O(n)。空集返回 nullopt，允许重复点与共线点。
template<class T>
optional<Circle> min_enclosing_circle(
    const vector<Point<T>> &points,uint64_t seed=chrono::steady_clock::now().time_since_epoch().count()){
	using P=Circle::P;
	vector<P> p;
	p.reserve(points.size());
	for(const auto &x:points) p.emplace_back(x);
	if(p.empty()) return nullopt;
	shuffle(p.begin(),p.end(),mt19937_64(seed));
	auto diameter=[](P a,P b){
		return Circle{a+(b-a)/2,dist(b-a)/2};
	};
	Circle c{p[0],0};
	for(int i=1;i<(int)p.size();++i)
		if(!c.contains(p[i])){
			c={p[i],0};
			for(int j=0;j<i;++j)
				if(!c.contains(p[j])){
					c=diameter(p[i],p[j]);
					for(int k=0;k<j;++k)
						if(!c.contains(p[k])){
							if(cross(p[i],p[j],p[k])!=0){
								P o=circumcenter(p[i],p[j],p[k]);
								c={o,dist(o-p[i])};
							} else{
								// 共线时最远点对给出直径。
								c=diameter(p[i],p[j]);
								auto x=diameter(p[i],p[k]),y=diameter(p[j],p[k]);
								if(x.r>c.r) c=x;
								if(y.r>c.r) c=y;
							}
						}
				}
		}
	return c;
}

template<class T>
optional<Circle> PointSet<T>::min_enclosing_circle(uint64_t seed) const{
	return ::min_enclosing_circle(p,seed);
}

#endif
