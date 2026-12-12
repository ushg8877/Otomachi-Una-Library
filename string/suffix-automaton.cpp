#ifndef OTOMACHI_STRING_SUFFIX_AUTOMATON_CPP
#define OTOMACHI_STRING_SUFFIX_AUTOMATON_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/string/suffix-automaton.cpp
//
////////////////////////////////////////////////////////////////
// 默认小写字母。数字串可用 DenseSAM<10,'0'>，连续字节可用 DenseSAM<256,0>。
// 默认首位空格占位，off=0 直接传原串。状态号不受 off 影响。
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

	// 匹配时默认直接传原串。文本带前导占位符时传 off=1。
	int longest_common_substring(string_view text,int off=0) const{
		assert((off==0||off==1)&&text.size()>=size_t(off));
		text.remove_prefix(off);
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

	// 用 O(n) 时间建后缀链接树并统计出现次数 siz。
	// 每次追加 s[i] 后调用 f(i,u)，回调下标从 off 开始。原串可写 build(s,f,true,0)。
	template<typename F>
	void build(string S,F &&f,bool keep_tree,int off=1){
		assert((off==0||(off==1&&!S.empty()&&S[0]==' '))&&S.size()<(INT_MAX-1)/2);
		set((int)S.size()-off);
		s=move(S);
		n=(int)s.size()-off;
		for(int i=off;i<n+off;i++){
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

	template<typename F,enable_if_t<is_invocable_v<F &,int &,int &>,int> = 0>
	void build(string S,F &&f){
		build(move(S),forward<F>(f),true);
	}

	// 只需要转移和出现次数时，跳过每个节点子数组的分配。此时 son 为空表，不调用 dfs。
	void build_counts(string S,int off=1){
		build(move(S),[](int,int){},false,off);
	}

	void build(string S,int off=1){
		build(move(S),[](int,int){},true,off);
	}
};

using SAM=DenseSAM<>;

#endif
