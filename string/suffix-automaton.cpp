////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/suffix-automaton.cpp
//
////////////////////////////////////////////////////////////////
// 默认小写字母。数字串可用 DenseSAM<10,'0'>，连续字节可用 DenseSAM<256,0>。
// 旧字符串接口保留前导空格。状态号从 0 开始，转移表按字符集大小分配。
template<int Sigma=26,int First='a'>
struct DenseSAM{
	static_assert(Sigma>0&&First>=0&&First+Sigma<=256);

	static int symbol(char c){
		int x=static_cast<unsigned char>(c)-First;
		assert(0<=x&&x<Sigma);
		return x;
	}

	// 根节点为 0。
	string s;
	int n=0,tot=0,lst=0;
	vector<array<int,Sigma>> ch;
	vector<int> fail,len,siz;
	vector<vector<int>> son;

	DenseSAM(){set();}

	void set(int m=0){
		assert(0<=m&&m<(INT_MAX-1)/2);
		n=tot=lst=0;
		s.clear();
		ch.assign(1,{});
		fail.assign(1,-1);
		len.assign(1,0);
		siz.assign(1,0);
		son.assign(1,{});
		ch.reserve(2*m+1);
		fail.reserve(2*m+1);
		len.reserve(2*m+1);
		siz.reserve(2*m+1);
		son.reserve(2*m+1);
	}

	int new_node(){
		assert(tot<INT_MAX-1);
		ch.push_back({});
		fail.push_back(0);
		len.push_back(0);
		siz.push_back(0);
		son.emplace_back();
		return ++tot;
	}

	inline int clone(int x){
		assert(tot<INT_MAX-1);
		ch.push_back(ch[x]);
		fail.push_back(fail[x]);
		len.push_back(0);
		siz.push_back(0);
		son.emplace_back();
		return ++tot;
	}

	// 追加一个字符，返回当前前缀对应的状态。
	int extend(char c){
		int x=symbol(c);
		int cur=new_node();
		len[cur]=len[lst]+1;
		while(lst!=-1&&!ch[lst][x]){
			ch[lst][x]=cur;
			lst=fail[lst];
		}
		if(lst==-1)
			fail[cur]=0;
		else{
			int p=ch[lst][x];
			if(len[p]==len[lst]+1)
				fail[cur]=p;
			else{
				int q=clone(p);
				len[q]=len[lst]+1;
				while(lst!=-1&&ch[lst][x]==p){
					ch[lst][x]=q;
					lst=fail[lst];
				}
				fail[p]=fail[cur]=q;
			}
		}
		lst=cur;
		return cur;
	}

	// 在自动机上匹配普通 0-based 文本，返回最长公共子串长度。
	int longest_common_substring(string_view text) const{
		int u=0,matched=0,best=0;
		for(char c:text){
			int x=symbol(c);
			while(u&&!ch[u][x]){
				u=fail[u];
				matched=len[u];
			}
			if(ch[u][x]){
				u=ch[u][x];
				best=max(best,++matched);
			}
		}
		return best;
	}

	ll distinct() const{
		ll ans=0;
		for(int u=1;u<=tot;++u) ans+=len[u]-len[fail[u]];
		return ans;
	}

	void output(){
		// 输出后缀自动机的结构。
		// 包括后缀链接、结束位置、长度等信息。
		cerr<<"string:"<<s<<endl;
		cerr<<"# node = "<<tot<<endl;
		cerr<<"fail: ";
		for(int i=0;i<=tot;i++) cerr<<fail[i]<<" \n"[i==tot];
		cerr<<"len: ";
		for(int i=0;i<=tot;i++) cerr<<len[i]<<" \n"[i==tot];
		cerr<<"siz: ";
		for(int i=0;i<=tot;i++) cerr<<siz[i]<<" \n"[i==tot];
	}

	void dfs(int u){
		vector<int> q{u};
		for(int i=0;i<(int)q.size();i++)
			for(int v:son[q[i]]) q.push_back(v);
		for(int i=(int)q.size()-1;i>0;i--) siz[fail[q[i]]]+=siz[q[i]];
	}

	// 首位空格占位，用 O(n) 时间建后缀链接树并统计出现次数 siz。
	// 每次追加 s[i] 后调用 f(i,u)，最后再汇总出现次数。
	template<typename F>
	void build(string S,F &&f,bool keep_tree){
		assert(!S.empty()&&S[0]==' '&&S.size()<(INT_MAX-1)/2);
		set((int)S.size()-1);
		s=move(S);
		n=(int)s.size()-1;
		for(int i=1;i<=n;i++){
			extend(s[i]);
			siz[lst]=1;
			f(i,lst);
		}
		vector<int> deg(tot+1),q;
		q.reserve(tot);
		for(int i=1;i<=tot;i++) deg[fail[i]]++;
		if(keep_tree){
			for(int i=0;i<=tot;i++)
				if(deg[i]) son[i].reserve(deg[i]);
			for(int i=1;i<=tot;i++) son[fail[i]].push_back(i);
		}
		for(int i=1;i<=tot;i++)
			if(!deg[i]) q.push_back(i);
		for(int i=0;i<(int)q.size();i++){
			int u=q[i],p=fail[u];
			siz[p]+=siz[u];
			if(!--deg[p]&&p) q.push_back(p);
		}
	}

	template<typename F>
	void build(string S,F &&f){
		build(move(S),forward<F>(f),true);
	}

	// 只需要转移和出现次数时，跳过每个节点子数组的分配。此时 son 为空表，不调用 dfs。
	void build_counts(string S){
		build(move(S),[](int,int){},false);
	}

	void build(string S){
		build(move(S),[](int,int){});
	}
};

using SAM=DenseSAM<>;
