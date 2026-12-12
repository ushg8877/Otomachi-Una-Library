// 已内嵌 geometry/basic.cpp geometry/calipers.cpp geometry/circle.cpp geometry/closest-pair.cpp geometry/convex-extreme.cpp geometry/half-plane.cpp geometry/polygon.cpp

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

#ifndef OTOMACHI_GEOMETRY_CLOSEST_PAIR_CPP
#define OTOMACHI_GEOMETRY_CLOSEST_PAIR_CPP

// 平面最近点对。O(n log n) 时间，O(n) 额外空间。
// 返回原数组中的两个下标，少于两个点时返回 {-1,-1}。平方距离应能用 Point<T>::calc 表示。
// vector<Point<int>> p{{0,0},{5,1},{4,1}}; auto [i,j]=closest_pair(p);
template<class T>
pair<int,int> closest_pair(const vector<Point<T>> &points,int base=0){
	assert(base==0||base==1);
	using Wide=typename Point<T>::calc;
	const int n=int(points.size());
	if(n<2) return {-1,-1};
	vector<int> order(n),buffer(n);
	iota(order.begin(),order.end(),0);
	auto by_x=[&](int i,int j){
		return points[i]<points[j];
	};
	if(!is_sorted(order.begin(),order.end(),by_x)) sort(order.begin(),order.end(),by_x);
	auto square=[](Wide x){
		return x*x;
	};
	auto distance2=[&](int i,int j){
		return square(Wide(points[i].x)-points[j].x)+square(Wide(points[i].y)-points[j].y);
	};
	pair<int,int> answer{order[0],order[1]};
	Wide best=distance2(order[0],order[1]);
	auto by_y=[&](int i,int j){
		return points[i].y<points[j].y;
	};
	// 进入时按 x 有序，返回时按 y 有序。归并缓冲区随后复用为中间条带。
	auto solve=[&](auto &&self,int l,int r) -> void{
		if(r-l<=1||best==0) return;
		// 小块直接枚举，按横坐标剪枝，同时省掉底部几层的归并。
		if(r-l<=16){
			for(int a=l;a<r;++a){
				int i=order[a];
				for(int b=a+1;b<r;++b){
					int j=order[b];
					Wide dx2=square(Wide(points[j].x)-points[i].x);
					if(dx2>=best) break;
					Wide d=dx2+square(Wide(points[j].y)-points[i].y);
					if(d<best){
						best=d;
						answer={i,j};
					}
				}
			}
			sort(order.begin()+l,order.begin()+r,by_y);
			return;
		}
		int mid=l+(r-l)/2;
		Wide cut=points[order[mid]].x;
		self(self,l,mid);
		self(self,mid,r);
		if(best==0) return;
		merge(order.begin()+l,order.begin()+mid,order.begin()+mid,order.begin()+r,buffer.begin()+l,by_y);
		copy(buffer.begin()+l,buffer.begin()+r,order.begin()+l);
		int count=0;
		for(int k=l;k<r;++k){
			int i=order[k];
			if(square(Wide(points[i].x)-cut)>=best) continue;
			for(int t=count-1;t>=0;--t){
				int j=buffer[t];
				Wide dy2=square(Wide(points[i].y)-points[j].y);
				if(dy2>=best) break;
				Wide d=dy2+square(Wide(points[i].x)-points[j].x);
				if(d<best){
					best=d;
					answer={i,j};
				}
			}
			buffer[count++]=i;
		}
	};
	solve(solve,0,n);
	return {answer.first+base,answer.second+base};
}

template<class T>
pair<int,int> PointSet<T>::closest_pair() const{
	return ::closest_pair(p,base);
}

#endif

#ifndef OTOMACHI_GEOMETRY_CONVEX_EXTREME_CPP
#define OTOMACHI_GEOMETRY_CONVEX_EXTREME_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/convex-extreme.cpp
//
////////////////////////////////////////////////////////////////
template<typename F>
int convex_min(int n,F val,int base=0){
	assert(n>0&&n<=INT_MAX-base&&(base==0||base==1));
	if(n==1) return base;
	int l=base,r=n+base;
	auto vl=val(base);
	bool a=val(base+1)>=vl;
	if(a&&vl<=val(n+base-1)) return base;
	while(l+1<r){
		int mid=l+(r-l)/2;
		auto v=val(mid),next=val(suf(mid,n,base));
		if(v<=next&&v<=val(mid-1)) return mid;
		bool b=next>=v;
		if(a!=b?a:(v>vl)==a){
			l=mid;
			vl=v;
			a=b;
		} else
			r=mid;
	}
	return r==n+base?base:r;
}

// 返回点积最大的顶点下标，O(log n)。凸包可顺时针或逆时针。
template<class T>
int support_index(const vector<Point<T>> &hull,const Point<T> &axis,int base=0){
	assert(base==0||base==1);
	return base+convex_min(int(hull.size()),[&](int i){return -(hull[i]^axis);});
}

// 要求顶点沿非空凸多边形边界排列，相邻三点不共线。
template<typename T>
auto min_cross(const vector<Point<T>> &a,Point<T> x){
	auto val=[&](int i){
		return a[i]*x;
	};
	return val(convex_min(a.size(),val));
}

// 兼容旧接口，此重载求 x*px+y*py 的最小值。
template<typename T>
long double min_cross(const vector<Point<T>> &a,long double x,long double y){
	auto val=[&](int i){
		return a[i].x*x+a[i].y*y;
	};
	return val(convex_min(a.size(),val));
}

// 要求非空严格凸包，axis 为查询方向。
template<class T>
int PointSet<T>::support_index(const Point<T> &axis) const{
	return ::support_index(p,axis,base);
}

#endif

#ifndef OTOMACHI_GEOMETRY_CONVEX_HULL_CPP
#define OTOMACHI_GEOMETRY_CONVEX_HULL_CPP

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
	return PointSet(::convex_hull(p,clockwise),base);
}

template<class T>
PointSet<T> PointSet<T>::convex_hull(bool clockwise)&&{
	return PointSet(::convex_hull(move(p),clockwise),base);
}

#endif

#ifndef OTOMACHI_GEOMETRY_HALF_PLANE_CPP
#define OTOMACHI_GEOMETRY_HALF_PLANE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/geometry/half-plane.cpp
//
////////////////////////////////////////////////////////////////
// 去掉重复端点，统一为逆时针顺序，并处理退化情形。
inline vector<Point<double>> polygon_normalize(vector<Point<double>> a){
	int n=0;
	for(auto p:a)
		if(!n||!same(a[n-1],p)) a[n++]=p;
	if(n>1&&same(a[0],a[n-1])) n--;
	a.resize(n);
	long double s=0;
	for(int i=1;i+1<n;i++)
		s+=cross(Point<long double>(a[0]),Point<long double>(a[i]),Point<long double>(a[i+1]));
	if(s<0) reverse(a.begin(),a.end());
	if(n>1&&!sgn(s)){
		auto [l,r]=minmax_element(a.begin(),a.end());
		if(same(*l, *r)) return {*l};
		return {*l, *r};
	}
	return a;
}

// 时间 O(n log n)。若方向已按极角排序，传 sorted=true 后只需 O(n)。
// 有界时按逆时针返回，保留点或线段。空集及无界区域返回空数组。
inline vector<Point<double>> half_plane_intersection(vector<Line> a,bool sorted=false){
	if(!sorted&&!is_sorted(a.begin(),a.end())) sort(a.begin(),a.end());
	int n=0;
	auto same_dir=[](const Line &a,const Line &b){
		return a.det(b)==0&&(Point<long double>(a.v)^Point<long double>(b.v))>0;
	};
	for(auto l:a){
		assert(l.v!=Point<double>());
		if(n&&same_dir(a[n-1],l)){
			if(a[n-1].side(l.p)>0) a[n-1]=l;
		} else
			a[n++]=l;
	}
	if(n>1&&same_dir(a[n-1],a[0])){
		if(a[0].side(a[n-1].p)>0) a[0]=a[n-1];
		n--;
	}
	if(n<3) return {};
	// 若有不小于 π 的方向间隔，则无法围成有界区域。
	for(int i=0;i<n;i++)
		if(a[i].det(a[suf(i,n)])<=0) return {};
	// 复用 a 中已经处理过的前缀存储队列。
	vector<Point<long double>> p(n);
	int l=0,r=0;
	for(int i=0;i<n;i++){
		Line x=a[i];
		while(r-l>1&&x.out(p[r-2])) r--;
		while(r-l>1&&x.out(p[l])) l++;
		if(r>l){
			long double d=a[r-1].det(x);
			if(d<=0) return {};
			p[r-1]=a[r-1].intersect_with_det(x,d);
		}
		a[r++]=x;
	}
	while(r-l>2&&a[l].out(p[r-2])) r--;
	while(r-l>2&&a[r-1].out(p[l])) l++;
	if(r-l<3) return {};
	long double d=a[r-1].det(a[l]);
	if(d<=0) return {};
	vector<Point<double>> ans;
	ans.reserve(r-l);
	for(int i=l;i+1<r;i++) ans.emplace_back(p[i]);
	ans.emplace_back(a[r-1].intersect_with_det(a[l],d));
	return polygon_normalize(move(ans));
}

// 两个凸多边形均按边界顺序给出，顺逆时针均可。仅支持 double，时间 O(n+m)。
// 返回逆时针多边形、线段的两个端点、单点或空数组。
inline vector<Point<double>> convex_intersection(vector<Point<double>> a,vector<Point<double>> b){
	a=polygon_normalize(move(a));
	b=polygon_normalize(move(b));
	if(a.empty()||b.empty()) return {};
	if(a.size()>b.size()) swap(a,b);
	if(b.size()<=2){
		vector<Point<double>> c;
		for(auto p:a)
			if(on_segment(p,b[0],b.back())) c.push_back(p);
		for(auto p:b)
			if(on_segment(p,a[0],a.back())) c.push_back(p);
		if(a.size()==2&&b.size()==2&&strict_intersect(a[0],a[1],b[0],b[1])){
			auto p=line_intersection(a[0],a[1],b[0],b[1]);
			if(p) c.push_back(*p);
		}
		return polygon_normalize(convex(move(c)));
	}
	if(a.size()<=2){
		Point<double> u=a.back()-a[0];
		long double l=0,r=1;
		for(int i=0;i<(int)b.size();i++){
			Line x(b[i],b[suf(i,b.size())]);
			Point<long double> v(x.v),w=Point<long double>(a[0])-Point<long double>(x.p);
			long double c=(v*w)/x.len,d=(v*Point<long double>(u))/x.len;
			if(!sgn(d)){
				if(c<-dx) return {};
				continue;
			}
			if(d>0)
				l=max(l,-c/d);
			else
				r=min(r,-c/d);
		}
		if(l>r) return {};
		return polygon_normalize({a[0]+u*(double)l,a[0]+u*(double)r});
	}
	auto edges=[](const vector<Point<double>> &a){
		vector<Line> b;
		b.reserve(a.size());
		for(int i=0;i<(int)a.size();i++) b.emplace_back(a[i],a[suf(i,a.size())]);
		rotate(b.begin(),min_element(b.begin(),b.end()),b.end());
		return b;
	};
	auto x=edges(a),y=edges(b);
	vector<Line> c;
	c.reserve(x.size()+y.size());
	merge(x.begin(),x.end(),y.begin(),y.end(),back_inserter(c));
	return half_plane_intersection(move(c),true);
}

#endif

#ifndef OTOMACHI_GEOMETRY_SEGMENT_HPP
#define OTOMACHI_GEOMETRY_SEGMENT_HPP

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

#endif

#ifndef OTOMACHI_GEOMETRY_POLYGON_CPP
#define OTOMACHI_GEOMETRY_POLYGON_CPP

template<class T=long long>
struct Polygon{
	vector<Point<T>> p; // 简单多边形，按边界顺序给出，末尾无需重复首点。

	// Polygon<T> poly{points,1} 从 1 编号，原始顶点数组 p 始终紧凑存放。
	int base=0;
	Point<T> &operator[](int i){return p[i-base];}
	const Point<T> &operator[](int i) const{return p[i-base];}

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

#endif

#ifndef OTOMACHI_GEOMETRY_ALL_HPP
#define OTOMACHI_GEOMETRY_ALL_HPP

// 几何全量入口，单项算法可直接包含对应文件。

#endif
