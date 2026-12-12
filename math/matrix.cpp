// 已内嵌 math/gaussian-elimination.cpp

#ifndef OTOMACHI_MATH_GAUSSIAN_ELIMINATION_CPP
#define OTOMACHI_MATH_GAUSSIAN_ELIMINATION_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/math/gaussian-elimination.cpp
//
////////////////////////////////////////////////////////////////
// 输入矩阵、解向量 x 均紧凑存放。pivot 和 where 的行列号从 Base 起，找不到主元记作 -1。
template<typename T,int Base=0>
struct Gauss{
	static_assert(Base==0||Base==1);
	static_assert(!is_integral_v<T>,"use a field type");
	long double eps=1e-12L;
	int rank=0;
	vector<int> where;
	vector<T> x;

	bool zero(const T &v) const{
		if constexpr(is_floating_point_v<T>)
			return abs(v)<=eps;
		else
			return !v;
	}

private:
	int pivot_index(const vector<vector<T>> &a,int r,int c) const{
		int p=-1;
		for(int i=r;i<(int)a.size();i++)
			if(!zero(a[i][c])){
				if constexpr(is_floating_point_v<T>){
					if(p==-1||abs(a[i][c])>abs(a[p][c])) p=i;
				} else
					return i;
			}
		return p;
	}

public:
	int pivot(const vector<vector<T>> &a,int r,int c) const{
		assert(r>=Base&&c>=Base);
		int p=pivot_index(a,r-Base,c-Base);
		return p<0?-1:p+Base;
	}

	// m 个未知数的增广矩阵。T 可以是域类型或浮点数。
	// 无解、多解、唯一解分别返回 -1、0、1。有解时 x 存放一组解。
	// 自由变量取零。rank 和 where 分别记录秩及主元所在行。
	int solve(vector<vector<T>> a,int m){
		assert(m>=0&&m<INT_MAX&&a.size()<INT_MAX&&eps>=0);
		int n=a.size();
		for(auto &v:a) assert(v.size()==(size_t)m+1);
		rank=0;
		where.assign(m+Base,-1);
		x.assign(m,T(0));
		for(int c=0;c<m&&rank<n;c++){
			int p=pivot_index(a,rank,c);
			if(p==-1) continue;
			if(p!=rank) swap(a[p],a[rank]);
			where[c+Base]=rank+Base;
			T z=T(1)/a[rank][c];
			a[rank][c]=T(1);
			auto &pivot_row=a[rank];
			for(int j=c+1;j<=m;j++) pivot_row[j]*=z;
			for(int i=rank+1;i<n;i++){
				T v=a[i][c];
				a[i][c]=T(0);
				if(zero(v)) continue;
				auto &row=a[i];
				for(int j=c+1;j<=m;j++) row[j]-=v*pivot_row[j];
			}
			rank++;
		}
		for(int i=rank;i<n;i++)
			if(!zero(a[i][m])){
				x.clear();
				return -1;
			}
		for(int c=m-1;c>=0;c--)
			if(where[c+Base]!=-1){
				int r=where[c+Base]-Base;
				x[c]=a[r][m];
				for(int j=c+1;j<m;j++) x[c]-=a[r][j]*x[j];
			}
		return rank==m?1:0;
	}

	// 拆开的系数矩阵和右端项。例：Gauss<double> g; g.solve({{1,1},{1,-1}}, {3,1});
	int solve(vector<vector<T>> coefficients,const vector<T> &rhs){
		assert(coefficients.size()==rhs.size());
		int columns=coefficients.empty()?0:coefficients.front().size();
		for(size_t i=0;i<rhs.size();++i){
			assert(coefficients[i].size()==size_t(columns));
			coefficients[i].push_back(rhs[i]);
		}
		return solve(move(coefficients),columns);
	}

	// 求方阵的行列式。浮点数使用 eps 判零。
	T det(vector<vector<T>> a) const{
		assert(a.size()<INT_MAX&&eps>=0);
		int n=a.size();
		for(auto &v:a) assert(v.size()==(size_t)n);
		T ans=1;
		for(int c=0;c<n;c++){
			int p=pivot_index(a,c,c);
			if(p==-1) return T(0);
			if(p!=c){
				swap(a[p],a[c]);
				ans=-ans;
			}
			ans*=a[c][c];
			if(c+1==n) break;
			T z=T(1)/a[c][c];
			for(int i=c+1;i<n;i++){
				T v=a[i][c];
				a[i][c]=T(0);
				if(zero(v)) continue;
				v*=z;
				for(int j=c+1;j<n;j++) a[i][j]-=v*a[c][j];
			}
		}
		return ans;
	}
};

#endif

#ifndef OTOMACHI_MATH_MATRIX_CPP
#define OTOMACHI_MATH_MATRIX_CPP

// 支持矩阵乘法、快速幂、任意模行列式以及域上的求逆和秩。
// Matrix<T> 的每一行等长。T 可取整数、浮点或 ModInt，整数运算须能用 T 表示。
// 自定义半环 S 提供 S{}、S::one()、operator+、operator*。普通数值沿用 T(0)、T(1)、operator+=。
// 例：Matrix<cp::MinPlus<int>> a(2, vector<cp::MinPlus<int>>(2)); // 先 include generic/semiring.hpp
// a[0][1]=cp::MinPlus<int>(4); a[1][0]=cp::MinPlus<int>(5); auto two=mat_pow(a,2); // two[0][0].value==9
namespace matrix_detail{
template<class T,class=void>
struct uses_semiring:false_type{};

template<class T>
struct uses_semiring<T,void_t<decltype(T::one())>>:true_type{};

template<class T>
T zero(){
	if constexpr(uses_semiring<T>::value)
		return T{};
	else
		return T(0);
}

template<class T>
T one(){
	if constexpr(uses_semiring<T>::value)
		return T::one();
	else
		return T(1);
}

// 对明确声明存储标准余数的 32 位模整数，可在一行内分批累加后统一取模。
template<class T,class=void>
struct can_batch:false_type{};

template<class T>
struct can_batch<T,void_t<typename T::canonical_mod32>>:true_type{};
} // 命名空间 matrix_detail
template<class T>
using Matrix=vector<vector<T>>;

// 矩阵依旧紧凑存储。mat_at<1>(a,i,j) 按 1 编号读写，省略模板参数时按 0 编号。
// Matrix<int> a{{1,2},{3,4}}; mat_at<1>(a,1,2)=7; // a[0][1]==7
template<int Base=0,class M>
decltype(auto) mat_at(M &a,int i,int j){
	static_assert(Base==0||Base==1);
	assert(Base<=i&&size_t(i-Base)<a.size());
	assert(Base<=j&&size_t(j-Base)<a[i-Base].size());
	return a[i-Base][j-Base];
}

template<class T>
Matrix<T> mat_mul(const Matrix<T> &a,const Matrix<T> &b){
	int k=(int)b.size(),m=k?(int)b[0].size():0;
	for(const auto &row:b) assert((int)row.size()==m);
	Matrix<T> c(a.size(),vector<T>(m,matrix_detail::zero<T>()));
	if constexpr(matrix_detail::can_batch<T>::value){
		if(m>=8&&k>=4){
			const ull mod=T::mod();
			// 批次开始时各项 < mod，每个乘积至多 (mod-1)^2。
			const int batch=int(min<ull>(k,(ULLONG_MAX-mod)/((mod-1)*(mod-1))));
			vector<ull> sum(m);
			for(size_t i=0;i<a.size();++i){
				assert((int)a[i].size()==k);
				fill(sum.begin(),sum.end(),0);
				for(int l=0,r;l<k;l=r){
					r=l+min(k-l,batch);
					for(int j=l;j<r;++j){
						ull weight=a[i][j].val();
						if(!weight) continue;
						const auto *row=b[j].data();
						for(int t=0;t<m;++t) sum[t]+=weight*row[t].val();
					}
					for(ull &x:sum) x%=mod;
				}
				for(int t=0;t<m;++t) c[i][t]=T::raw(unsigned(sum[t]));
			}
			return c;
		}
	}
	for(size_t i=0;i<a.size();++i){
		assert((int)a[i].size()==k);
		for(int j=0;j<k;++j){
			const auto &weight=a[i][j];
			// 普通整数允许跳过零项。半环不要求可比较，浮点仍保留 IEEE 乘法语义。
			if constexpr(is_integral_v<T>)
				if(!weight) continue;
			for(int t=0;t<m;++t){
				if constexpr(matrix_detail::uses_semiring<T>::value||is_same_v<T,bool>)
					c[i][t]=c[i][t]+weight*b[j][t];
				else
					c[i][t]+=weight*b[j][t];
			}
		}
	}
	return c;
}

template<class T>
Matrix<T> mat_pow(Matrix<T> a,unsigned long long e){
	int n=(int)a.size();
	for(const auto &row:a) assert((int)row.size()==n);
	if(!e){
		Matrix<T> id(n,vector<T>(n,matrix_detail::zero<T>()));
		for(int i=0;i<n;++i) id[i][i]=matrix_detail::one<T>();
		return id;
	}
	// 略去单位矩阵的第一次乘法，不改变其余乘法的结合次序。
	while(!(e&1)){
		a=mat_mul(a,a);
		e>>=1;
	}
	if(e==1) return a;
	Matrix<T> res=a;
	a=mat_mul(a,a);
	e>>=1;
	while(e){
		if(e&1) res=mat_mul(res,a);
		e>>=1;
		if(e) a=mat_mul(a,a);
	}
	return res;
}

// 右乘列向量。例：mat_apply_pow(Matrix<int>{{1,1},{1,0}},5,{1,0}) 得到 {8,5}。
template<class T>
vector<T> mat_apply(const Matrix<T> &a,const vector<T> &v){
	vector<T> result(a.size(),matrix_detail::zero<T>());
	for(size_t i=0;i<a.size();++i){
		assert(a[i].size()==v.size());
		for(size_t j=0;j<v.size();++j){
			if constexpr(matrix_detail::uses_semiring<T>::value||is_same_v<T,bool>)
				result[i]=result[i]+a[i][j]*v[j];
			else
				result[i]+=a[i][j]*v[j];
		}
	}
	return result;
}

// 求 A^e v。每个置位只用 O(n²) 乘向量，平方仍为 O(n³)。
template<class T>
vector<T> mat_apply_pow(Matrix<T> a,ull e,vector<T> v){
	assert(a.size()==v.size());
	for(const auto &row:a) assert(row.size()==a.size());
	while(e){
		if(e&1) v=mat_apply(a,v);
		e>>=1;
		if(e) a=mat_mul(a,a);
	}
	return v;
}

// 任意正模数的行列式。每列至多做 O(log mod) 次整行的辗转相除。
// 主元 p 不必可逆。若 g=gcd(p,mod) 整除下方元素 v，即可直接解 p*t=v (mod mod)。
// 如不能整除，则先对这两行做欧几里得消元，g 至少减半。
long long det_mod(Matrix<long long> a,long long mod){
	assert(mod>0);
	int n=(int)a.size();
	for(auto &row:a){
		assert((int)row.size()==n);
		for(ll &v:row){
			v%=mod;
			if(v<0) v+=mod;
		}
	}
	auto subtract=[&](vector<ll> &dst,const vector<ll> &src,int first,ll t){
		if(!t) return;
		// mod < 2^32 时，两个余数的积和一次修正均能用 ull 表示。
		if(mod<=UINT_MAX){
			for(int j=first;j<n;++j){
				ll v=dst[j]-ll(ull(t)*src[j]%ull(mod));
				dst[j]=v<0?v+mod:v;
			}
		} else{
			for(int j=first;j<n;++j){
				ll v=dst[j]-ll((__int128)t*src[j]%mod);
				dst[j]=v<0?v+mod:v;
			}
		}
	};
	ll ans=1%mod;
	for(int i=0;i<n;++i){
		ll g=0,inv=0;
		for(int j=i+1;j<n;++j){
			ll v=a[j][i];
			if(!v) continue;
			if(!g){
				ll p=a[i][i],q=mod,x=1,y=0;
				while(q){
					ll t=p/q;
					p-=t*q;
					swap(p,q);
					x-=t*y;
					swap(x,y);
				}
				g=p;
				inv=x<0?x+mod:x;
			}
			if(v%g==0){
				ll t=(__int128)(v/g)*inv%mod;
				subtract(a[j],a[i],i+1,t);
				a[j][i]=0;
				continue;
			}
			while(a[j][i]){
				ll t=a[i][i]/a[j][i];
				subtract(a[i],a[j],i,t);
				swap(a[i],a[j]);
				ans=ans?mod-ans:0;
			}
			g=0;
		}
		if(!a[i][i]) return 0;
		ans=(__int128)ans*a[i][i]%mod;
	}
	return ans;
}

// Gauss<T> 使用与求解方程组相同的选主元与零判据。T 为浮点数或域类型。
template<class T,int Base>
struct Gauss;

template<class T>
int mat_rank(Matrix<T> a,long double eps=1e-12L){
	int m=a.empty()?0:(int)a[0].size();
	for(auto &row:a){
		assert((int)row.size()==m);
		row.push_back(T(0));
	}
	Gauss<T,0> g;
	g.eps=eps;
	g.solve(std::move(a),m);
	return g.rank;
}

// Gauss-Jordan，O(n^3)。奇异矩阵返回 nullopt。
template<class T>
optional<Matrix<T>> mat_inverse(Matrix<T> a,long double eps=1e-12L){
	int n=(int)a.size();
	Gauss<T,0> g;
	g.eps=eps;
	for(int i=0;i<n;++i){
		assert((int)a[i].size()==n);
		a[i].resize(2*n,T(0));
		a[i][i+n]=T(1);
	}
	for(int i=0;i<n;++i){
		int p=g.pivot(a,i,i);
		if(p<0) return nullopt;
		swap(a[p],a[i]);
		T inv=T(1)/a[i][i];
		for(int j=i;j<2*n;++j) a[i][j]*=inv;
		for(int k=0;k<n;++k)
			if(k!=i){
				T f=a[k][i];
				if(g.zero(f)) continue;
				a[k][i]=T(0);
				for(int j=i+1;j<2*n;++j) a[k][j]-=f*a[i][j];
			}
	}
	for(auto &row:a) row.erase(row.begin(),row.begin()+n);
	return a;
}

#endif
