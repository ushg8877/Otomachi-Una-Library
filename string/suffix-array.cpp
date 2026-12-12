////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/suffix-array.cpp
//
////////////////////////////////////////////////////////////////
struct SA{
	// 用 SA-IS 在线性时间内构造后缀数组。
	int n=0,m=0;
	vector<int> lms,cnt,sa,rk;
	vector<unsigned char> s;
	vector<char> typ;

	void set(){
		n=m=0;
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
		for(int i=1;i<=n;i++) cerr<<s[i-1];
		cerr<<'\n';
		cerr<<"sa: ";
		for(int i=1;i<=n;i++) cerr<<sa[i]<<" \n"[i==n];
		cerr<<"rk: ";
		for(int i=1;i<=n;i++) cerr<<rk[i]<<" \n"[i==n];
	}

	void build(const string &S,int M=128){
		// M 表示字符集大小，0 留作哨兵。
		assert(!S.empty()&&S[0]==' '&&1<=M&&M<=256&&S.size()<(INT_MAX-1024)/2);
		n=(int)S.size()-1;
		m=M;
		// 每次递归得到的新串至多为原串的一半。
		lms.resize(n+1);
		cnt.resize(m+max(m,n+1));
		sa.resize(n+1);
		rk.resize(n+1);
		rk[0]=0;
		s.resize(n+1);
		s[n]=0;
		typ.resize(2*n+2);
		memcpy(s.data(),S.data()+1,n);
		assert(all_of(s.begin(),s.begin()+n,[&](unsigned c){return c&&c<unsigned(m);}));
		sais(n+1,m,s.data(),typ.data(),lms.data(),cnt.data());
		for(int i=1;i<=n;i++) sa[i]++,rk[sa[i]]=i;
	}
};

// SA_LCP L; L.build(sa); L.lcp(i,j); // 下标从 1 开始
// 构建时间和空间均为 O(n)，查询时间 O(1)。
struct SA_LCP{
	int n=0;
	vector<int> rk,height;
	Linear_RMQ<int> st;

	void build(const SA &S){
		n=S.n;
		rk=S.rk;
		height.assign(n+1,0);
		st.set();
		assert((int)S.sa.size()==n+1&&(int)rk.size()==n+1);
		for(int i=1,k=0;i<=n;i++){
			int r=rk[i];
			if(r==1){
				k=0;
				continue;
			}
			int j=S.sa[r-1];
			while(i+k<=n&&j+k<=n&&S.s[i+k-1]==S.s[j+k-1]) k++;
			height[r]=k;
			if(k) k--;
		}
		st.build(height);
	}

	void build(const string &s,int M=128){
		SA S;
		S.build(s,M);
		build(S);
	}

	int lcp(int i,int j) const{
		assert(1<=min(i,j)&&max(i,j)<=n);
		if(i==j) return n-i+1;
		int l=rk[i],r=rk[j];
		if(l>r) swap(l,r);
		l++;
		return st.ask(l,r);
	}

	int ask(int i,int j) const{return lcp(i,j);}

	// O(1) 比较两个 1-based 闭区间，结果为 -1、0 或 1。
	int compare(int l,int r,int x,int y) const{
		assert(1<=l&&l<=r&&r<=n&&1<=x&&x<=y&&y<=n);
		int a=r-l+1,b=y-x+1;
		if(lcp(l,x)>=min(a,b)) return (a>b)-(a<b);
		return rk[l]<rk[x]?-1:1;
	}
};

// SA_LCS L; L.build(" ababa"); L.lcs(i,j);
// 求前缀 s[1..i] 与 s[1..j] 的最长公共后缀。
// 构建时间和空间均为 O(n)，查询时间 O(1)，下标 0 表示空前缀。
// 查询下标指前缀的右端点。
struct SA_LCS{
	int n=0;
	SA_LCP st;

	void build(string s,int M=128){
		assert(!s.empty()&&s[0]==' ');
		n=(int)s.size()-1;
		reverse(s.begin()+1,s.end());
		st.build(s,M);
	}

	void build(const SA &S){
		n=S.n;
		string s(n+1,' ');
		reverse_copy(S.s.begin(),S.s.begin()+n,s.begin()+1);
		st.build(s,S.m);
	}

	int lcs(int i,int j) const{
		assert(0<=min(i,j)&&max(i,j)<=n);
		return !i||!j?0:st.lcp(n-i+1,n-j+1);
	}

	int ask(int i,int j) const{return lcs(i,j);}
};

// 请先粘贴 data-structure/linear-rmq.cpp。
