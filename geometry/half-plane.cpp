// 已内嵌 geometry/convex-hull.cpp geometry/line.cpp geometry/predicates.hpp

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
