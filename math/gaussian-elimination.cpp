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
