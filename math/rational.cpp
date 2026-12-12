#ifndef OTOMACHI_MATH_RATIONAL_CPP
#define OTOMACHI_MATH_RATIONAL_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/rational.cpp
//
////////////////////////////////////////////////////////////////
struct Rat{
	ll p=0,q=1;
	Rat()=default;

	Rat(ll a,ll b=1){ *this=make(a,b);}

	// 约分为互质的 p/q，保证 q>0。输入和约分后的结果须能用 ll 表示。
	// 不要直接修改 p 或 q。
	static Rat make(__int128 a,__int128 b){
		assert(b);
		if(b<0) a=-a,b=-b;
		__int128 x=a<0?-a:a,y=b;
		if(b!=1){
			while(y>ULLONG_MAX||x>ULLONG_MAX){
				if(!y) break;
				__int128 t=x%y;
				x=y;
				y=t;
			}
			if(y) x=std::gcd(ull(x),ull(y));
			if(x!=1){
				a/=x;
				b/=x;
			}
		}
		assert(LLONG_MIN<=a&&a<=LLONG_MAX&&b<=LLONG_MAX);
		Rat r;
		r.p=a;
		r.q=b;
		return r;
	}

	friend Rat operator+(Rat a,Rat b){return make((__int128)a.p*b.q+(__int128)b.p*a.q,(__int128)a.q*b.q);}

	friend Rat operator-(Rat a,Rat b){return make((__int128)a.p*b.q-(__int128)b.p*a.q,(__int128)a.q*b.q);}

	friend Rat operator*(Rat a,Rat b){return make((__int128)a.p*b.p,(__int128)a.q*b.q);}

	friend Rat operator/(Rat a,Rat b){return make((__int128)a.p*b.q,(__int128)a.q*b.p);}

	explicit operator bool() const{return p!=0;}

	explicit operator long double() const{return (long double)p/q;}

	// 向下、向上取整，包含负数情形。例：Rat(-3,2).floor()==-2。
	ll floor() const{return p/q-(p%q<0);}

	ll ceil() const{return p/q+(p%q>0);}

	Rat operator-() const{
		assert(p!=LLONG_MIN);
		Rat r=*this;
		r.p=-p;
		return r;
	}

	Rat &operator+=(Rat b){return *this=*this+b;}

	Rat &operator-=(Rat b){return *this=*this-b;}

	Rat &operator*=(Rat b){return *this=*this*b;}

	Rat &operator/=(Rat b){return *this=*this/b;}

	friend bool operator==(Rat a,Rat b){return a.p==b.p&&a.q==b.q;}

	friend bool operator!=(Rat a,Rat b){return !(a==b);}

	friend bool operator<(Rat a,Rat b){return (__int128)a.p*b.q<(__int128)b.p*a.q;}

	friend bool operator>(Rat a,Rat b){return b<a;}

	friend bool operator<=(Rat a,Rat b){return !(b<a);}

	friend bool operator>=(Rat a,Rat b){return !(a<b);}

	friend ostream &operator<<(ostream &o,Rat a){return o<<a.p<<'/'<<a.q;}
};

#endif
