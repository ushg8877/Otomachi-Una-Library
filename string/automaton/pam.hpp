#pragma once
#include "../basic.hpp"
#include "automaton-node.hpp"

namespace cp::seq{
// PAM 的 0、1 分别为长度 -1、0 的虚根；真实节点从 2 开始。O(n log |Σ|)。
template<class S>
auto build_pam(const S &s){
	using Node=AutomatonNode<typename S::value_type>;
	std::vector<Node> a(2);
	a.reserve(s.size()+2);
	a[0].len=-1;
	a[0].link=a[1].link=0;
	int last=1;
	for(int i=0;i<int(s.size());++i){
		auto fit=[&](int u){
			while(i-a[u].len-1<0||!(s[i-a[u].len-1]==s[i])) u=a[u].link;
			return u;
		};
		int p=fit(last);
		auto it=a[p].next.find(s[i]);
		if(it!=a[p].next.end())
			last=it->second;
		else{
			int u=a.size();
			a.emplace_back();
			a[u].len=a[p].len+2;
			a[u].first_end=i;
			a[u].link=a[u].len==1?1:a[fit(a[p].link)].next.at(s[i]);
			a[p].next[s[i]]=u;
			last=u;
		}
		++a[last].occ;
	}
	for(int u=int(a.size())-1;u>=2;--u) a[a[u].link].occ+=a[u].occ;
	return a;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_pam() const{return seq::build_pam(s);}
} // 命名空间 cp
