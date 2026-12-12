// 已内嵌 math/big-int.cpp

#ifndef OTOMACHI_MATH_BIG_INT_CPP
#define OTOMACHI_MATH_BIG_INT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/big-int.cpp
//
////////////////////////////////////////////////////////////////
struct BigInt{
	static constexpr int base=1000000000;
	vector<int> a;
	int sign=1;

	BigInt(long long x=0){
		unsigned long long y=x;
		if(x<0) sign=-1,y=0-y;
		for(;y;y/=base) a.push_back(y%base);
	}

	void trim(){
		while(!a.empty()&&!a.back()) a.pop_back();
		if(a.empty()) sign=1;
	}

	explicit operator bool() const{return !a.empty();}

	int cmp_abs(const BigInt &b) const{
		if(a.size()!=b.a.size()) return a.size()<b.a.size()?-1:1;
		for(int i=(int)a.size()-1;i>=0;i--)
			if(a[i]!=b.a[i]) return a[i]<b.a[i]?-1:1;
		return 0;
	}

	int cmp(const BigInt &b) const{return sign!=b.sign?(sign<b.sign?-1:1):sign*cmp_abs(b);}

	bool operator<(const BigInt &b) const{return cmp(b)<0;}

	bool operator>(const BigInt &b) const{return cmp(b)>0;}

	bool operator<=(const BigInt &b) const{return cmp(b)<=0;}

	bool operator>=(const BigInt &b) const{return cmp(b)>=0;}

	bool operator==(const BigInt &b) const{return sign==b.sign&&a==b.a;}

	bool operator!=(const BigInt &b) const{return !(*this==b);}

	BigInt operator-() const{
		BigInt b=*this;
		if(b) b.sign=-b.sign;
		return b;
	}

	BigInt operator+() const{return *this;}

	// 累加 |b|*s，s=+1 或 -1。供 += 和 -= 使用，避免构造临时大整数。
	BigInt &add(const BigInt &b,int s){
		if(!b) return *this;
		if(!*this){
			*this=b;
			sign=s;
			return *this;
		}
		int n=a.size(),m=b.a.size(),carry=0;
		if(sign==s){
			a.resize(max(n,m));
			for(int i=0;i<m||(carry&&i<n);i++){
				int x=a[i]+(i<m?b.a[i]:0)+carry;
				carry=x>=base;
				a[i]=x-carry*base;
			}
			if(carry) a.push_back(carry);
			return *this;
		} else{
			int c=cmp_abs(b);
			if(!c){
				a.clear();
				sign=1;
				return *this;
			}
			a.resize(max(n,m));
			for(int i=0;i<m||(carry&&i<n);i++){
				int x=a[i]-(i<m?b.a[i]:0);
				if(c<0) x=-x;
				x-=carry;
				carry=x<0;
				a[i]=x+(carry?base:0);
			}
			if(c<0) sign=s;
		}
		trim();
		return *this;
	}

	BigInt operator+(const BigInt &b) const{
		BigInt c=*this;
		c+=b;
		return c;
	}

	BigInt operator-(const BigInt &b) const{
		BigInt c=*this;
		c-=b;
		return c;
	}

	// 去掉最低的 l 个数位，再乘以 x。
	BigInt mul(int x,int l=0) const{
		assert(0<=x&&x<base&&0<=l&&l<=(int)a.size());
		if(!x||l==(int)a.size()) return 0;
		if(x==1&&!l) return *this;
		BigInt c;
		c.sign=sign;
		c.a.resize(a.size()-l+1);
		long long carry=0;
		for(int i=l;i<(int)a.size();i++){
			long long y=1ll*a[i]*x+carry;
			c.a[i-l]=y%base;
			carry=y/base;
		}
		c.a.back()=carry;
		c.trim();
		return c;
	}

	// 正变换按频率抽取，逆变换按时间抽取。每个模数独立缓存单位根。
	template<int P>
	static int power(int a,int n){
		int b=1;
		for(;n;n>>=1,a=1ll*a*a%P)
			if(n&1) b=1ll*b*a%P;
		return b;
	}

	template<int P>
	static void ntt(vector<int> &a,bool inv){
		int n=a.size();
		static vector<int> w{0,1};
		for(int k=w.size();k<n;k*=2){
			w.resize(k*2);
			int z=power<P>(3,(P-1)/(k*2));
			for(int i=k/2;i<k;i++){
				w[i*2]=w[i];
				w[i*2+1]=1ll*w[i]*z%P;
			}
		}
		if(!inv){
			for(int k=n/2;k;k/=2)
				for(int i=0;i<n;i+=k*2)
					for(int j=0;j<k;j++){
						int x=a[i+j],y=a[i+j+k];
						a[i+j]=x+y>=P?x+y-P:x+y;
						a[i+j+k]=1ll*(x>=y?x-y:x-y+P)*w[k+j]%P;
					}
		} else{
			for(int k=1;k<n;k*=2)
				for(int i=0;i<n;i+=k*2)
					for(int j=0;j<k;j++){
						int x=a[i+j],y=1ll*a[i+j+k]*w[k+j]%P;
						a[i+j]=x+y>=P?x+y-P:x+y;
						a[i+j+k]=x>=y?x-y:x-y+P;
					}
			reverse(a.begin()+1,a.end());
			int z=power<P>(n,P-2);
			for(int &x:a) x=1ll*x*z%P;
		}
	}

	template<int P>
	static vector<int> conv(const int *a,int n,const int *b,int m){
		if(n<m){
			swap(a,b);
			swap(n,m);
		}
		int step=n>2*m?m:n,k=1;
		while(k<3*(step+m)-1) k*=2;
		assert(k<=(1<<25));
		vector<int> x(k),y(k),c(3*(n+m)-1);
		auto put=[](vector<int> &x,const int *a,int n){
			fill(x.begin(),x.end(),0);
			for(int i=0;i<n;i++){
				x[i*3]=a[i]%1000;
				x[i*3+1]=a[i]/1000%1000;
				x[i*3+2]=a[i]/1000000;
			}
		};
		put(y,b,m);
		ntt<P>(y,false);
		for(int l=0;l<n;l+=step){
			int len=min(step,n-l);
			if(a==b&&n==m)
				x=y;
			else{
				put(x,a+l,len);
				ntt<P>(x,false);
			}
			for(int i=0;i<k;i++) x[i]=1ll*x[i]*y[i]%P;
			ntt<P>(x,true);
			for(int i=0;i<3*(len+m)-1;i++){
				int &v=c[l*3+i];
				v+=x[i];
				if(v>=P) v-=P;
			}
		}
		return c;
	}

	static void mul_ntt(const int *a,int n,const int *b,int m,int *c){
		const int P=167772161,Q=469762049;
		static const int inv=power<Q>(P,Q-2);
		auto x=conv<P>(a,n,b,m),y=conv<Q>(a,n,b,m);
		long long carry=0;
		int v=0,p=1;
		for(int i=0;i<3*(n+m);i++){
			if(i<(int)x.size()){
				int t=1ll*(y[i]-x[i]+Q)*inv%Q;
				carry+=x[i]+1ll*P*t;
			}
			v+=(carry%1000)*p;
			carry/=1000;
			p*=1000;
			if(i%3==2) c[i/3]=v,v=0,p=1;
		}
		assert(!carry);
	}

	BigInt operator*(const BigInt &b) const{
		BigInt c;
		if(!*this||!b) return c;
		c.sign=sign*b.sign;
		c.a.resize(a.size()+b.a.size());
		int l=0,r=0;
		while(!a[l]) l++;
		while(!b.a[r]) r++;
		int n=a.size()-l,m=b.a.size()-r;
		const int *x=a.data()+l, *y=b.a.data()+r;
		int *z=c.a.data()+l+r;
		// 单个有效数位时按位带进位，避免逐列求和及反复储存中间结果。
		if(n==1||m==1){
			if(n<m){
				swap(x,y);
				swap(n,m);
			}
			ll carry=0;
			for(int i=0;i<n;++i){
				ll value=1LL*x[i]*y[0]+carry;
				z[i]=value%base;
				carry=value/base;
			}
			z[n]=carry;
			c.trim();
			return c;
		}
		// 每列至多 16 项时可用 ull 累加。
		if(min(n,m)>128){
			mul_ntt(x,n,y,m,z);
		} else if(min(n,m)<=16){
			unsigned long long carry=0;
			for(int k=0;k<n+m-1;k++){
				for(int i=max(0,k-m+1);i<=min(k,n-1);i++) carry+=1ull*x[i]*y[k-i];
				z[k]=carry%base;
				carry/=base;
			}
			z[n+m-1]=carry;
		} else{
			// 中等长度每列累加至多 128 项，先累加再进位，避免每项除法。
			__uint128_t carry=0;
			for(int k=0;k<n+m-1;++k){
				for(int i=max(0,k-m+1);i<=min(k,n-1);++i) carry+=1ULL*x[i]*y[k-i];
				z[k]=carry%base;
				carry/=base;
			}
			z[n+m-1]=carry;
		}
		c.trim();
		return c;
	}

	// 整数幂，约定 0^0=1。例：BigInt(2).pow(100)。
	BigInt pow(ull k) const{
		BigInt result=1,base_value=*this;
		while(k){
			if(k&1) result*=base_value;
			k>>=1;
			if(k) base_value*=base_value;
		}
		return result;
	}

	// 按基数 10^9 整块移位，向零截断。
	BigInt shift(int k) const{
		BigInt b;
		if(k>=0){
			if(!*this) return b;
			b.a.resize(a.size()+k);
			copy(a.begin(),a.end(),b.a.begin()+k);
		} else if((size_t)(-(long long)k)<a.size())
			b.a.assign(a.begin()-k,a.end());
		if(b) b.sign=sign;
		return b;
	}

	// 求 floor(base^(2*n)/a)，要求 a>0 且 a.a.back()>=base/2。
	static BigInt reciprocal(const BigInt &a){
		assert(a&&a.sign==1&&a.a.back()>=base/2);
		int n=a.a.size();
		BigInt p=BigInt(1).shift(2*n);
		if(n<=64) return p.divmod(a,false).first;
		int k=(n-1)/2;
		BigInt x=reciprocal(a.shift(-k));
		BigInt q=x.mul(2).shift(k)-(x*x*a).shift(-2*(n-k));
		BigInt r=p-q*a;
		while(r.sign<0){
			q-=1;
			r+=a;
		}
		while(r>=a){
			q+=1;
			r-=a;
		}
		return q;
	}

	// 两个参数均已规范化且为正数。所有块共用一个倒数。
	static pair<BigInt,BigInt> div_fast(const BigInt &a,const BigInt &b){
		int m=b.a.size(),n=a.a.size();
		assert(a>=b&&b.sign==1);
		if(n<2*m-2){
			int k=2*m-n-2;
			BigInt q=div_fast(a.shift(-k),b.shift(-k)).first;
			BigInt r=a-q*b;
			while(r.sign<0){
				q-=1;
				r+=b;
			}
			return {move(q),move(r)};
		}
		BigInt inv=reciprocal(b),q,r;
		q.a.resize(n-m+1);
		for(int i=(n-1)/m*m;i>=0;i-=m){
			BigInt x;
			x.a.resize(r.a.size()+m);
			copy(r.a.begin(),r.a.end(),x.a.begin()+m);
			copy_n(a.a.begin()+i,min(m,n-i),x.a.begin());
			x.trim();
			BigInt t=(x*inv).shift(-2*m);
			r=x-t*b;
			while(r>=b){
				t+=1;
				r-=b;
			}
			assert(r.sign==1&&(!t||i+t.a.size()<=q.a.size()));
			if(t) copy(t.a.begin(),t.a.end(),q.a.begin()+i);
		}
		q.trim();
		return {move(q),move(r)};
	}

	// 除法向零截断，非零余数与被除数同号。
	// 只需要商时设 rem=false。
	pair<BigInt,BigInt> divmod(const BigInt &b,bool rem=true) const{
		assert(b);
		if(cmp_abs(b)<0) return {0,rem?*this:BigInt()};
		BigInt q,r;
		q.sign=sign*b.sign;
		// 暂时去掉除数末尾的零块，最后在余数 r 中还原低位。
		int k=0;
		while(!b.a[k]) k++;
		int n=a.size()-k,m=b.a.size()-k;
		if(m==1){
			q.a.resize(n);
			long long carry=0;
			for(int i=n-1;i>=0;i--){
				long long x=carry*base+a[i+k];
				q.a[i]=x/b.a[k];
				carry=x%b.a[k];
			}
			q.trim();
			if(rem){
				r.sign=sign;
				r.a.resize(k+(carry!=0));
				copy_n(a.begin(),k,r.a.begin());
				if(carry) r.a[k]=carry;
				r.trim();
			}
			return {move(q),move(r)};
		}
		int norm=base/(b.a.back()+1);
		BigInt x=mul(norm,k),y=b.mul(norm,k);
		if(m>128&&n-m>128&&1ll*m*(n-m)>2000000){
			x.sign=y.sign=1;
			auto z=div_fast(x,y);
			q=move(z.first);
			q.sign=sign*b.sign;
			q.trim();
			if(rem){
				r=z.second.divmod(BigInt(norm),false).first;
				r.a.insert(r.a.begin(),a.begin(),a.begin()+k);
				r.sign=sign;
				r.trim();
			}
			return {move(q),move(r)};
		}
		x.a.resize(n+1);
		q.a.resize(n-m+1);
		for(int i=n-m;i>=0;i--){
			long long v=1ll*x.a[i+m]*base+x.a[i+m-1];
			long long d=min(v/y.a[m-1],(long long)base-1);
			long long t=v-d*y.a[m-1];
			while(t<base&&d*y.a[m-2]>t*base+x.a[i+m-2]){
				d--;
				t+=y.a[m-1];
			}
			long long carry=0;
			for(int j=0;j<m;j++){
				long long z=d*y.a[j]+carry;
				int v=x.a[i+j]-z%base;
				x.a[i+j]=v+(v<0?base:0);
				carry=z/base+(v<0);
			}
			x.a[i+m]-=carry;
			if(x.a[i+m]<0){
				d--;
				int carry=0;
				for(int j=0;j<m;j++){
					int v=x.a[i+j]+y.a[j]+carry;
					carry=v>=base;
					x.a[i+j]=v-carry*base;
				}
				x.a[i+m]+=carry;
			}
			q.a[i]=d;
		}
		q.trim();
		if(rem){
			r.sign=sign;
			r.a.resize(m+k);
			long long carry=0;
			copy_n(a.begin(),k,r.a.begin());
			for(int i=m-1;i>=0;i--){
				long long v=carry*base+x.a[i];
				r.a[i+k]=v/norm;
				carry=v%norm;
			}
			r.trim();
		}
		return {move(q),move(r)};
	}

	// 除法向零截断，除数不能为零。
	BigInt operator/(const BigInt &b) const{return divmod(b,false).first;}

	BigInt operator%(const BigInt &b) const{return divmod(b).second;}

	BigInt &operator+=(const BigInt &b){return add(b,b.sign);}

	BigInt &operator-=(const BigInt &b){return add(b,-b.sign);}

	BigInt &operator*=(const BigInt &b){return *this=*this*b;}

	BigInt &operator/=(const BigInt &b){return *this=*this/b;}

	BigInt &operator%=(const BigInt &b){return *this=*this%b;}

	static bool parse(const string &s,BigInt &x){
		if(s.empty()) return false;
		int l=(s[0]=='+'||s[0]=='-');
		if(l==(int)s.size()) return false;
		BigInt y;
		y.sign=s[0]=='-'?-1:1;
		y.a.reserve((s.size()-l+8)/9);
		for(int r=s.size();r>l;r-=9){
			int v=0;
			for(int i=max(l,r-9);i<r;i++){
				if(s[i]<'0'||s[i]>'9') return false;
				v=v*10+s[i]-'0';
			}
			y.a.push_back(v);
		}
		y.trim();
		x=move(y);
		return true;
	}

	friend istream &operator>>(istream &in,BigInt &x){
		string s;
		if(in>>s&&!parse(s,x)) in.setstate(ios::failbit);
		return in;
	}

	string str() const{
		if(!*this) return "0";
		string s;
		if(sign<0) s+='-';
		if(a.size()>2) s.reserve(s.size()+9*a.size());
		s+=to_string(a.back());
		// 低位统一写满 9 位。先扩容一次，避免逐块构造字符串。
		size_t start=s.size();
		s.resize(start+9*(a.size()-1),'0');
		for(int i=(int)a.size()-2;i>=0;--i){
			unsigned x=a[i];
			for(int j=8;j>=0;--j){
				s[start+j]=char('0'+x%10);
				x/=10;
			}
			start+=9;
		}
		return s;
	}

	friend ostream &operator<<(ostream &out,const BigInt &x){return out<<x.str();}
};

// 半欧几里得算法，递归底层用 Lehmer 算法。下文为内部变换矩阵。
struct BigInt_GCD{
	using Mat=array<BigInt,4>;

	static Mat unit(){return {1,0,0,1};}

	static void apply(Mat &t,BigInt &a,BigInt &b){
		BigInt x=t[0]*a+t[1]*b,y=t[2]*a+t[3]*b;
		a=move(x);
		b=move(y);
		if(a.sign<0){
			a.sign=1;
			t[0]=-t[0];
			t[1]=-t[1];
		}
		if(b.sign<0){
			b.sign=1;
			t[2]=-t[2];
			t[3]=-t[3];
		}
		if(a<b){
			swap(a,b);
			swap(t[0],t[2]);
			swap(t[1],t[3]);
		}
	}

	static Mat mul(const Mat &a,const Mat &b){
		return {
		    a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]};
	}

	static void step(BigInt &a,BigInt &b,Mat &t){
		auto [q,r]=a.divmod(b);
		a=move(b);
		b=move(r);
		BigInt x=t[0]-q*t[2],y=t[1]-q*t[3];
		t[0]=move(t[2]);
		t[1]=move(t[3]);
		t[2]=move(x);
		t[3]=move(y);
	}

	// 批量处理上下界估算结果一致的商。
	static bool lehmer(BigInt &a,BigInt &b,Mat &t){
		int n=a.a.size(),m=b.a.size();
		if(n<2||m+1<n) return false;
		const int B=BigInt::base;
		long long x=1ll*a.a[n-1]*B+a.a[n-2];
		long long y=m==n?1ll*b.a[n-1]*B+b.a[n-2]:b.a.back();
		long long u=1,v=0,w=0,z=1;
		while(y+w>0&&y+z>0&&x+u>=0&&x+v>=0){
			long long q=(x+u)/(y+w);
			if(!q||q!=(x+v)/(y+z)) break;
			__int128 s=(__int128)u-q*(__int128)w;
			__int128 r=(__int128)v-q*(__int128)z;
			if(s<=-B||s>=B||r<=-B||r>=B) break;
			long long h=x-q*y;
			x=y;
			y=h;
			u=w;
			v=z;
			w=s;
			z=r;
		}
		if(!v) return false;
		Mat r{u,v,w,z};
		apply(r,a,b);
		t=mul(r,t);
		return true;
	}

	static Mat half(BigInt &a,BigInt &b){
		int n=a.a.size(),m=n/2;
		Mat t=unit();
		if((int)b.a.size()<=m) return t;
		if(n<=64){
			while((int)b.a.size()>m)
				if(!lehmer(a,b,t)) step(a,b,t);
			return t;
		}
		BigInt x=a.shift(-m),y=b.shift(-m);
		t=half(x,y);
		apply(t,a,b);
		if((int)b.a.size()<=m) return t;
		step(a,b,t);
		if((int)b.a.size()<=m) return t;
		int k=max(0,2*m-(int)a.a.size());
		x=a.shift(-k);
		y=b.shift(-k);
		Mat r=half(x,y);
		apply(r,a,b);
		return mul(r,t);
	}
};

// 返回非负最大公约数，约定 gcd(0,0)=0。可移动传参以避免拷贝。
BigInt gcd(BigInt a,BigInt b){
	a.sign=b.sign=1;
	if(a<b) swap(a,b);
	while(b){
		if(a.a.size()<=2){
			auto value=[](const BigInt &a){
				long long x=0;
				for(int i=(int)a.a.size()-1;i>=0;i--) x=x*BigInt::base+a.a[i];
				return x;
			};
			return BigInt(std::gcd(value(a),value(b)));
		}
		if(a.a.size()>64)
			BigInt_GCD::half(a,b);
		else{
			auto t=BigInt_GCD::unit();
			if(BigInt_GCD::lehmer(a,b,t)) continue;
		}
		if(b){
			a%=b;
			swap(a,b);
		}
	}
	return a;
}

// NTT 长度至多为 2^25，长度悬殊的乘法会自动分块。

#endif

#ifndef OTOMACHI_MATH_PARTISAN_GAME_CPP
#define OTOMACHI_MATH_PARTISAN_GAME_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/partisan-game.cpp
//
////////////////////////////////////////////////////////////////
struct Dyadic{
	BigInt p=0;
	int k=0; // 约分后的 p/2^k，不要直接修改 p 或 k。

	Dyadic(BigInt _p=0,int _k=0):p(move(_p)),k(_k){
		assert(k>=0);
		if(!p){
			k=0;
			return;
		}
		// 基数 10^9 含 2^9，观察最低块即可一次约去至多 9 个因子 2。
		while(k&&p.a[0]%2==0){
			int bits=min(k,__builtin_ctz(unsigned(p.a[0])|512u));
			p/=1<<bits;
			k-=bits;
		}
	}

	static BigInt mul2(BigInt x,int k){
		assert(k>=0);
		while(k>=29){
			x=x.mul(1<<29);
			k-=29;
		}
		if(k) x=x.mul(1<<k);
		return x;
	}

	Dyadic operator-() const{return Dyadic(-p,k);}

	Dyadic operator+(const Dyadic &b) const{
		int t=max(k,b.k);
		return Dyadic(mul2(p,t-k)+mul2(b.p,t-b.k),t);
	}

	Dyadic operator-(const Dyadic &b) const{return *this+(-b);}

	Dyadic &operator+=(const Dyadic &b){return *this=*this+b;}

	Dyadic &operator-=(const Dyadic &b){return *this=*this-b;}

	int cmp(const Dyadic &b) const{
		if(k==b.k) return p.cmp(b.p);
		if(k<b.k) return mul2(p,b.k-k).cmp(b.p);
		return p.cmp(mul2(b.p,k-b.k));
	}

	bool operator==(const Dyadic &b) const{return k==b.k&&p==b.p;}

	bool operator!=(const Dyadic &b) const{return !(*this==b);}

	bool operator<(const Dyadic &b) const{return cmp(b)<0;}

	bool operator>(const Dyadic &b) const{return cmp(b)>0;}

	bool operator<=(const Dyadic &b) const{return cmp(b)<=0;}

	bool operator>=(const Dyadic &b) const{return cmp(b)>=0;}

	// 严格位于 l 和 r 之间的最简二进有理数。nullopt 表示该端无界。
	static Dyadic between(optional<Dyadic> l,optional<Dyadic> r){
		assert(!l||!r||*l<*r);
		Dyadic zero;
		if((!l||*l<zero)&&(!r||zero<*r)) return zero;
		if(r&&*r<=zero) return -between(-*r,l?optional<Dyadic>(-*l):nullopt);
		// 此处 l>=0。寻找能让分数落在 (l,r) 内的最小分母。
		auto next=[&](int t){
			BigInt p=t>=l->k?mul2(l->p,t-l->k):l->p/mul2(1,l->k-t);
			return Dyadic(p+1,t);
		};
		if(!r) return next(0);
		assert(max(l->k,r->k)<INT_MAX);
		int lo=0,hi=max(l->k,r->k)+1;
		while(lo<hi){
			int mid=lo+(hi-lo)/2;
			if(next(mid)<*r)
				hi=mid;
			else
				lo=mid+1;
		}
		return next(lo);
	}

	friend ostream &operator<<(ostream &o,const Dyadic &x){
		o<<x.p;
		if(x.k) o<<'/'<<mul2(1,x.k);
		return o;
	}
};

struct Partisan_Game{
private:
	struct node{
		vector<int> l,r;
		optional<Dyadic> num;
		int nim=-1;
	};

	// intern() 只在末尾插入，deque 保证递归求和、取负期间已有节点的引用有效。
	deque<node> a;
	map<pair<vector<int>,vector<int>>,int> pool;
	map<pair<int,int>,bool> cmp;
	map<pair<int,int>,int> sum;
	map<int,int> neg;
	map<string,int> id;
	vector<string> name;
	vector<array<vector<int>,2>> edg;
	vector<int> val;
	bool ready=false;

	int intern(vector<int> l,vector<int> r){
		for(auto p:{&l, &r}){
			sort(p->begin(),p->end());
			p->erase(unique(p->begin(),p->end()),p->end());
		}
		assert(a.size()<INT_MAX);
		int u=a.size();
		auto [it,fresh]=pool.try_emplace(make_pair(move(l),move(r)),u);
		if(!fresh) return it->second;
		a.push_back({it->first.first,it->first.second,nullopt,-1});
		return u;
	}

	// G<=H 当且仅当不存在满足 G^L>=H 的左选项，也不存在满足 H^R<=G 的右选项。
	bool le(int u,int v){
		if(u==v) return true;
		if(a[u].num&&a[v].num) return *a[u].num<=*a[v].num;
		auto key=make_pair(u,v);
		auto it=cmp.find(key);
		if(it!=cmp.end()) return it->second;
		for(int x:a[u].l)
			if(le(v,x)) return cmp[key]=false;
		for(int x:a[v].r)
			if(le(x,u)) return cmp[key]=false;
		return cmp[key]=true;
	}

	void prune(vector<int> &v,bool right){
		if(v.size()<2) return;
		vector<int> b;
		b.reserve(v.size());
		for(int x:v){
			bool bad=false;
			for(int y:b)
				if(right?le(y,x):le(x,y)){
					bad=true;
					break;
				}
			if(bad) continue;
			int t=0;
			for(int y:b)
				if(!(right?le(x,y):le(y,x))) b[t++]=y;
			b.resize(t);
			b.push_back(x);
		}
		v=move(b);
	}

	int make(vector<int> l,vector<int> r){
		while(true){
			prune(l,false);
			prune(r,true);
			int u=intern(l,r);
			bool changed=false;
			for(int side=0;side<2&&!changed;side++){
				auto &v=side?r:l;
				for(int i=0;i<(int)v.size()&&!changed;i++){
					auto &reply=side?a[v[i]].l:a[v[i]].r;
					for(int x:reply)
						if(side?le(u,x):le(x,u)){
							// 用此应对后的选项替换可逆选项。
							auto &to=side?a[x].r:a[x].l;
							v.erase(v.begin()+i);
							v.insert(v.end(),to.begin(),to.end());
							changed=true;
							break;
						}
				}
			}
			if(changed) continue;
			optional<Dyadic> lo,hi;
			bool number=true;
			for(int x:l){
				if(!a[x].num){
					number=false;
					break;
				}
				if(!lo||*lo<*a[x].num) lo=a[x].num;
			}
			for(int x:r){
				if(!a[x].num){
					number=false;
					break;
				}
				if(!hi||*a[x].num<*hi) hi=a[x].num;
			}
			if(number&&(!lo||!hi||*lo<*hi)) a[u].num=Dyadic::between(lo,hi);
			if(a[u].l==a[u].r){
				vector<int> vis(a[u].l.size()+1);
				bool impartial=true;
				for(int x:a[u].l){
					if(a[x].nim<0){
						impartial=false;
						break;
					}
					if(a[x].nim<(int)vis.size()) vis[a[x].nim]=1;
				}
				if(impartial){
					int k=0;
					while(vis[k]) k++;
					a[u].nim=k;
				}
			}
			return u;
		}
	}

	int add(int u,int v){
		if(u>v) swap(u,v);
		if(!u) return v;
		auto key=make_pair(u,v);
		auto it=sum.find(key);
		if(it!=sum.end()) return it->second;
		const auto &x=a[u];
		const auto &y=a[v];
		vector<int> l,r;
		l.reserve(x.l.size()+y.l.size());
		r.reserve(x.r.size()+y.r.size());
		for(int w:x.l) l.push_back(add(w,v));
		for(int w:y.l) l.push_back(add(u,w));
		for(int w:x.r) r.push_back(add(w,v));
		for(int w:y.r) r.push_back(add(u,w));
		return sum[key]=make(move(l),move(r));
	}

	int minus(int u){
		auto it=neg.find(u);
		if(it!=neg.end()) return it->second;
		const auto &x=a[u];
		vector<int> l,r;
		l.reserve(x.r.size());
		r.reserve(x.l.size());
		for(int v:x.r) l.push_back(minus(v));
		for(int v:x.l) r.push_back(minus(v));
		int v=make(move(l),move(r));
		neg[u]=v;
		neg[v]=u;
		return v;
	}

	int node_id(const string &s){
		auto it=id.find(s);
		if(it!=id.end()) return it->second;
		assert(name.size()<INT_MAX);
		int u=name.size();
		id[s]=u;
		name.push_back(s);
		edg.push_back({});
		ready=false;
		return u;
	}

	void print_value(int u,ostream &o) const{
		if(a[u].num){
			o<<*a[u].num;
			return;
		}
		if(a[u].nim>=0){
			o<<'*';
			if(a[u].nim!=1) o<<a[u].nim;
			return;
		}
		o<<'{';
		for(int side=0;side<2;side++){
			if(side) o<<'|';
			auto &v=side?a[u].r:a[u].l;
			for(int i=0;i<(int)v.size();i++){
				if(i) o<<',';
				print_value(v[i],o);
			}
		}
		o<<'}';
	}

public:
	struct Game{
	private:
		Partisan_Game *g;
		int u;
		friend struct Partisan_Game;

		Game(Partisan_Game *_g,int _u):g(_g),u(_u){}

	public:
		// 析取和，每回合恰好在一个分量中操作。
		Game operator+(const Game &b) const{
			assert(g==b.g);
			return Game(g,g->add(u,b.u));
		}

		Game operator-() const{return Game(g,g->minus(u));}

		Game operator-(const Game &b) const{return *this+(-b);}

		Game &operator+=(const Game &b){return *this=*this+b;}

		Game &operator-=(const Game &b){return *this=*this-b;}

		// 这是偏序。例如 * 和 0 不可比，两个方向的 <= 均为假。
		bool operator<=(const Game &b) const{
			assert(g==b.g);
			return g->le(u,b.u);
		}

		bool operator>=(const Game &b) const{return b<=*this;}

		bool operator==(const Game &b) const{return *this<=b&&b<=*this;}

		bool operator!=(const Game &b) const{return !(*this==b);}

		bool operator<(const Game &b) const{return *this<=b&&!(b<=*this);}

		bool operator>(const Game &b) const{return b<*this;}

		// 若该博弈是数，返回精确的二进有理数，否则返回 nullopt。
		optional<Dyadic> number() const{return g->a[u].num;}

		// 无路可走者负，返回获胜方 'L' 或 'R'。
		char winner(char first='L') const{
			assert(first=='L'||first=='R');
			return first=='L'?(g->le(u,0)?'R':'L'):(g->le(0,u)?'L':'R');
		}

		void print(ostream &o) const{g->print_value(u,o);}

		friend ostream &operator<<(ostream &o,const Game &x){
			x.print(o);
			return o;
		}
	};

	Partisan_Game(){set();}

	// 清空全部状态，此前返回的 Game 对象均失效。
	void set(){
		a.clear();
		pool.clear();
		cmp.clear();
		sum.clear();
		neg.clear();
		id.clear();
		name.clear();
		edg.clear();
		val.clear();
		ready=false;
		int u=intern({},{});
		a[u].num=Dyadic();
		a[u].nim=0;
		neg[0]=0;
	}

	// 设置或覆盖双方的操作列表。未指定后继的标签视为终止状态。
	void add(const string &s,const vector<string> &l,const vector<string> &r){
		int u=node_id(s);
		vector<int> x,y;
		for(auto &t:l) x.push_back(node_id(t));
		for(auto &t:r) y.push_back(node_id(t));
		edg[u]={move(x),move(y)};
		ready=false;
	}

	// 从汇点到源点计算有向无环图，get 和 print 会自动调用。
	// 一般博弈的规范化与求和可能耗费指数级时间和空间。
	void solve(){
		if(ready) return;
		int n=name.size();
		vector<int> deg(n),q;
		vector<vector<int>> rev(n);
		for(int u=0;u<n;u++)
			for(int side=0;side<2;side++){
				for(int v:edg[u][side]){
					deg[u]++;
					rev[v].push_back(u);
				}
			}
		for(int u=0;u<n;u++)
			if(!deg[u]) q.push_back(u);
		val.resize(n);
		for(int i=0;i<(int)q.size();i++){
			int u=q[i];
			vector<int> l,r;
			for(int v:edg[u][0]) l.push_back(val[v]);
			for(int v:edg[u][1]) r.push_back(val[v]);
			val[u]=make(move(l),move(r));
			for(int v:rev[u])
				if(!--deg[v]) q.push_back(v);
		}
		assert((int)q.size()==n);
		ready=true;
	}

	// 查询已有标签。调用 add() 后，先前返回的 Game 对象仍保留原值。
	Game get(const string &s){
		auto it=id.find(s);
		assert(it!=id.end());
		solve();
		return Game(this,val[it->second]);
	}

	// 输出每个标签、规范值和双方分别先手时的胜者。
	void print(ostream &o=cout){
		solve();
		for(int i=0;i<(int)name.size();i++){
			Game x(this,val[i]);
			o<<name[i]<<" = "<<x<<"; L: "<<x.winner('L');
			o<<", R: "<<x.winner('R')<<'\n';
		}
	}
};

// 输入必须是有向无环图。
// 适用于小规模博弈。使用 Game 期间不得销毁或移动所属的 Partisan_Game。

#endif
