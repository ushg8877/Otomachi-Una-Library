// 已内嵌 string/suffix-array.cpp

#ifndef OTOMACHI_DATA_STRUCTURE_LINEAR_RMQ_CPP
#define OTOMACHI_DATA_STRUCTURE_LINEAR_RMQ_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/linear-rmq.cpp
//
////////////////////////////////////////////////////////////////
template<typename T,bool MAX=false,int Base=0>
struct Linear_RMQ{
	static_assert(Base==0||Base==1);

private:
	// 单个 unsigned 存 32 个候选，下标不超过 31 位，块间 ST 表的总项数小于 n+32。
	static constexpr int block_size=32,block_shift=5;
	int n=0;
	vector<T> a;
	vector<unsigned> candidates;
	vector<vector<int>> st;

	bool better(int x,int y) const{
		if constexpr(MAX)
			return a[y]<a[x];
		else
			return a[x]<a[y];
	}

	int best_index(int x,int y) const{return better(y,x)?y:x;}

	int within_block(int l,int r) const{
		// 每个右端点存单调栈下标的位图。屏蔽 l 之前的候选后，最低位即最左最优位置。
		unsigned s=candidates[r]&(~0u<<(l&(block_size-1)));
		return (r&-block_size)+__builtin_ctz(s);
	}

public:
	void set(){
		n=0;
		a.clear();
		candidates.clear();
		st.clear();
	}

	// 预处理时间和空间均为 O(n)，MAX=true 时求最大值，否则求最小值。
	void build(vector<T> v){
		assert(v.size()<(size_t)INT_MAX);
		a=move(v);
		n=a.size();
		candidates.resize(n);
		st.clear();
		if(!n) return;
		int m=((n-1)>>block_shift)+1;
		st.resize(32-__builtin_clz((unsigned)m));
		st[0].resize(m);
		for(int b=0;b<m;b++){
			int l=b<<block_shift,len=min(block_size,n-l);
			unsigned s=0;
			for(int i=0;i<len;i++){
				while(s){
					int j=31-__builtin_clz(s);
					if(!better(l+i,l+j)) break;
					s^=1u<<j;
				}
				s|=1u<<i;
				candidates[l+i]=s;
			}
			st[0][b]=l+__builtin_ctz(s);
		}
		for(int k=1;k<(int)st.size();k++){
			st[k].resize(m-(1<<k)+1);
			for(int i=0;i<(int)st[k].size();i++)
				st[k][i]=best_index(st[k-1][i],st[k-1][i+(1<<(k-1))]);
		}
	}

	// build 紧凑传入 n 项，位置从 Base 开始。O(1) 返回闭区间 [l,r] 中最靠左的最优位置。
	int pos(int l,int r) const{
		l-=Base;
		r-=Base;
		assert(0<=l&&l<=r&&r<n);
		int x=l>>block_shift,y=r>>block_shift;
		if(x==y) return Base+within_block(l,r);
		int ans=within_block(l,((x+1)<<block_shift)-1);
		if(x+1<y){
			int k=31-__builtin_clz((unsigned)(y-x-1));
			ans=best_index(ans,best_index(st[k][x+1],st[k][y-(1<<k)]));
		}
		return Base+best_index(ans,(y<<block_shift)+__builtin_ctz(candidates[r]));
	}

	decltype(auto) get(int l,int r) const{return a[pos(l,r)-Base];}

	T ask(int l,int r) const{return get(l,r);}
};

// 模板结束 data-structure/linear-rmq.cpp
/////////////////////////

#endif

#ifndef OTOMACHI_STRING_SUFFIX_ARRAY_CPP
#define OTOMACHI_STRING_SUFFIX_ARRAY_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/suffix-array.cpp
//
////////////////////////////////////////////////////////////////
struct SA{
	// 用 SA-IS 在线性时间内构造后缀数组。
	int n=0,m=0,base=1;
	vector<int> lms,cnt,sa,rk;
	vector<unsigned char> s;
	vector<char> typ;

	void set(){
		n=m=0;
		base=1;
		lms.clear();
		cnt.clear();
		sa.clear();
		rk.clear();
		s.clear();
		typ.clear();
	}

	template<typename T>
	void sais(int n,int m,T s[],char typ[],int lms[],int cnt[]){
		int n1=0,ch=-1;
		typ[n-1]=1;
		for(int i=n-2;i>=0;i--) typ[i]=s[i]==s[i+1]?typ[i+1]:s[i]<s[i+1];
		memset(cnt,0,sizeof(int)*m);
		for(int i=0;i<n;i++) cnt[(int)s[i]]++;
		partial_sum(cnt,cnt+m,cnt);
		for(int i=1;i<n;i++)
			if(typ[i-1]==0&&typ[i]==1) typ[i]=2,lms[n1++]=i;
		auto induced_sort=[&](const int v[]){
			fill(sa.begin(),sa.begin()+n,0);
			int *cur=cnt+m;
			auto pL=[&](const int x){
				sa[cur[(int)s[x]]++]=x;
			};
			auto pR=[&](const int x){
				sa[--cur[(int)s[x]]]=x;
			};
			copy(cnt,cnt+m,cur);
			for(int i=n1-1;i>=0;i--) pR(v[i]);
			// 桶首由前一个桶的末尾给出，桶 0 仅含哨兵。
			cur[0]=0;
			copy(cnt,cnt+m-1,cur+1);
			for(int i=0;i<n;i++)
				if(sa[i]>0&&typ[sa[i]-1]==0) pL(sa[i]-1);
			copy(cnt,cnt+m,cur);
			for(int i=n-1;i>=0;i--)
				if(sa[i]>0&&typ[sa[i]-1]) pR(sa[i]-1);
		};
		auto lms_equal=[&](int x,int y){
			if(s[x]==s[y])
				while(s[++x]==s[++y]&&typ[x]==typ[y])
					if(typ[x]==2||typ[y]==2) return true;
			return false;
		};
		induced_sort(lms);
		// 只有哨兵是 LMS 时，第一次诱导排序已经给出答案。
		if(n1<=1) return;
		int *s1=remove_if(sa.data(),sa.data()+n,[&](int x){return typ[x]!=2;});
		// 相邻 LMS 子串不同才分配新名字。哨兵的名字固定为 0。
		for(int i=0;i<n1;i++){
			if(i<2||!lms_equal(sa[i],sa[i-1])) ++ch;
			s1[sa[i]>>1]=ch;
		}
		for(int i=0;i<n1;i++) s1[i]=s1[lms[i]>>1];
		if(ch+1<n1)
			sais(n1,ch+1,s1,typ+n,lms+n1,cnt+m);
		else
			for(int i=0;i<n1;i++) sa[s1[i]]=i;
		for(int i=0;i<n1;i++) lms[n1+i]=lms[sa[i]];
		induced_sort(lms+n1);
	}

	void output(){
		// 输出原串、后缀数组及排名。
		cerr<<"string: ";
		for(int i=0;i<n;i++) cerr<<s[i];
		cerr<<'\n';
		cerr<<"sa: ";
		for(int i=0;i<n;i++) cerr<<sa[i+base]<<" \n"[i==n-1];
		cerr<<"rk: ";
		for(int i=0;i<n;i++) cerr<<rk[i+base]<<" \n"[i==n-1];
	}

	// 默认首位空格占位。build(s,256,0) 直接传原串。sa 与 rk 均从 off 编号。
	void build(const string &S,int M=128,int off=1){
		// M 表示字符集大小，0 留作哨兵。
		assert((off==0||(off==1&&!S.empty()&&S[0]==' '))&&1<=M&&M<=256 &&
		       S.size()<(INT_MAX-1024)/2);
		base=off;
		n=(int)S.size()-base;
		m=M;
		// 每次递归得到的新串至多为原串的一半。
		lms.resize(n+1);
		cnt.resize(m+max(m,n+1));
		sa.resize(n+1);
		rk.resize(n+base);
		if(base) rk[0]=0;
		s.resize(n+1);
		s[n]=0;
		typ.resize(2*n+2);
		memcpy(s.data(),S.data()+base,n);
		assert(all_of(s.begin(),s.begin()+n,[&](unsigned c){return c&&c<unsigned(m);}));
		sais(n+1,m,s.data(),typ.data(),lms.data(),cnt.data());
		// 去掉空后缀，原先有占位时沿用下标 0 存哨兵。
		if(base){
			for(int i=1;i<=n;i++) rk[++sa[i]]=i;
		} else{
			for(int i=0;i<n;i++){
				sa[i]=sa[i+1];
				rk[sa[i]]=i;
			}
			sa.resize(n);
		}
	}
};

// SA_LCP L; L.build(sa); L.lcp(i,j); // 下标与 sa 一致
// 构建时间和空间均为 O(n)，查询时间 O(1)。
struct SA_LCP{
	int n=0,base=1;
	vector<int> rk,height;
	Linear_RMQ<int> st;

	void build(const SA &S){
		n=S.n;
		base=S.base;
		rk=S.rk;
		height.assign(n+base,0);
		st.set();
		assert((int)S.sa.size()==n+base&&(int)rk.size()==n+base);
		for(int i=base,k=0;i<n+base;i++){
			int r=rk[i];
			if(r==base){
				k=0;
				continue;
			}
			int j=S.sa[r-1];
			while(i+k<n+base&&j+k<n+base&&S.s[i+k-base]==S.s[j+k-base]) k++;
			height[r]=k;
			if(k) k--;
		}
		st.build(height);
	}

	void build(const string &s,int M=128,int off=1){
		SA S;
		S.build(s,M,off);
		build(S);
	}

	int lcp(int i,int j) const{
		assert(base<=min(i,j)&&max(i,j)<n+base);
		if(i==j) return n-i+base;
		int l=rk[i],r=rk[j];
		if(l>r) swap(l,r);
		l++;
		return st.ask(l,r);
	}

	int ask(int i,int j) const{return lcp(i,j);}

	// O(1) 比较两个闭区间，结果为 -1、0 或 1。
	int compare(int l,int r,int x,int y) const{
		assert(base<=l&&l<=r&&r<n+base&&base<=x&&x<=y&&y<n+base);
		int a=r-l+1,b=y-x+1;
		if(lcp(l,x)>=min(a,b)) return (a>b)-(a<b);
		return rk[l]<rk[x]?-1:1;
	}
};

// SA_LCS L; L.build(" ababa"); L.lcs(i,j);
// 求前缀 s[base..i] 与 s[base..j] 的最长公共后缀。
// 构建时间和空间均为 O(n)，查询时间 O(1)，下标 base-1 表示空前缀。
// 查询下标指前缀的右端点。
struct SA_LCS{
	int n=0;
	SA_LCP st;

	void build(string s,int M=128,int off=1){
		assert(off==0||(off==1&&!s.empty()&&s[0]==' '));
		n=(int)s.size()-off;
		reverse(s.begin()+off,s.end());
		st.build(s,M,off);
	}

	void build(const SA &S){
		n=S.n;
		string s(n+S.base,' ');
		reverse_copy(S.s.begin(),S.s.begin()+n,s.begin()+S.base);
		st.build(s,S.m,S.base);
	}

	int lcs(int i,int j) const{
		int base=st.base;
		assert(base-1<=min(i,j)&&max(i,j)<n+base);
		int mirror=n-1+2*base;
		return min(i,j)<base?0:st.lcp(mirror-i,mirror-j);
	}

	int ask(int i,int j) const{return lcs(i,j);}
};

#endif

#ifndef OTOMACHI_STRING_RUNS_CPP
#define OTOMACHI_STRING_RUNS_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/runs.cpp
//
////////////////////////////////////////////////////////////////
struct Runs{
public:
	// 默认首位空格占位，off=0 直接传原串。字节取值 1..255，返回排序去重后的三元组 {l,r,p}。
	// [l,r] 是最小周期为 p 的极大区间，r-l+1>=2*p，下标从 off 开始。
	// 时间 O(n log n)，空间 O(n)。
	vector<array<int,3>> build(const string &s,int off=1) const{
		assert((off==0||(off==1&&!s.empty()&&s[0]==' '))&&s.size()<(INT_MAX-1024)/2);
		int n=(int)s.size()-off;
		for(int i=off;i<n+off;i++) assert((unsigned char)s[i]>0);
		vector<array<int,3>> ans;
		if(n<2) return ans;
		SA_LCP a;
		SA_LCS b;
		a.build(s,256,off);
		b.build(s,256,off);
		vector<int> st;
		st.reserve(n);
		for(int op=0;op<2;op++){
			st.clear();
			for(int i=n+off-1;i>=off;i--){
				int r=0;
				while(!st.empty()){
					int j=st.back();
					if(!op){
						if(a.rk[i]>=a.rk[j]){
							r=s[i]==s[j]?a.ask(i,j):0;
							break;
						}
					} else{
						// 首字符不同时就能确定顺序，省去一次区间最小值查询。
						r=s[i]==s[j]?a.ask(i,j):0;
						// 反转字符集顺序时仍保留短前缀优先的规则。
						if(j+r>=n+off||(unsigned char)s[i+r]<(unsigned char)s[j+r]) break;
					}
					st.pop_back();
				}
				if(!st.empty()){
					int j=st.back(),p=j-i;
					int l=i>off&&s[i-1]==s[j-1]?b.ask(i-1,j-1):0;
					// 同一 run 只在首个 Lyndon 根处上报，避免长周期串产生大量重复候选。
					if(l<p&&l+r>=p) ans.push_back({i-l,j+r-1,p});
				}
				st.push_back(i);
			}
		}
		sort(ans.begin(),ans.end());
		ans.erase(unique(ans.begin(),ans.end()),ans.end());
		return ans;
	}
};

#endif
