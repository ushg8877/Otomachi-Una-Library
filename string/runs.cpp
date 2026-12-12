////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/runs.cpp
//
////////////////////////////////////////////////////////////////
struct Runs{
public:
	// 首位空格占位，字节取值 1..255，返回排序去重后的三元组 {l,r,p}。
	// [l,r] 是最小周期为 p 的极大区间，r-l+1>=2*p，下标从 1 开始。
	// 时间 O(n log n)，空间 O(n)。
	vector<array<int,3>> build(const string &s) const{
		assert(!s.empty()&&s[0]==' '&&s.size()<(INT_MAX-1024)/2);
		int n=(int)s.size()-1;
		for(int i=1;i<=n;i++) assert((unsigned char)s[i]>0);
		vector<array<int,3>> ans;
		if(n<2) return ans;
		SA_LCP a;
		SA_LCS b;
		a.build(s,256);
		b.build(s,256);
		vector<int> st;
		st.reserve(n);
		for(int op=0;op<2;op++){
			st.clear();
			for(int i=n;i>=1;i--){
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
						if(j+r>n||(unsigned char)s[i+r]<(unsigned char)s[j+r]) break;
					}
					st.pop_back();
				}
				if(!st.empty()){
					int j=st.back(),p=j-i;
					int l=i>1&&s[i-1]==s[j-1]?b.ask(i-1,j-1):0;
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

// 请先粘贴 data-structure/linear-rmq.cpp、string/suffix-array.cpp。
