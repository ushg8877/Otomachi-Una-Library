#pragma once
#include "../basic.hpp"
#include "automaton-node.hpp"

namespace cp::seq{
template<class S>
auto build_sam(const S &s){
	using Node=AutomatonNode<typename S::value_type>;
	std::vector<Node> a(1);
	a.reserve(2*s.size()+1);
	int last=0;
	for(int i=0;i<int(s.size());++i){
		const auto &c=s[i];
		int u=a.size();
		a.emplace_back();
		a[u].len=a[last].len+1;
		a[u].occ=1;
		a[u].first_end=i;
		int p=last;
		int target=-1;
		while(p!=-1){
			auto [it,inserted]=a[p].next.try_emplace(c,u);
			if(!inserted){
				target=it->second;
				break;
			}
			p=a[p].link;
		}
		if(p==-1)
			a[u].link=0;
		else{
			int q=target;
			if(a[q].len==a[p].len+1)
				a[u].link=q;
			else{
				int v=a.size();
				a.push_back(a[q]);
				a[v].len=a[p].len+1;
				a[v].occ=0;
				while(p!=-1){
					auto it=a[p].next.find(c);
					if(it==a[p].next.end()||it->second!=q) break;
					it->second=v;
					p=a[p].link;
				}
				a[q].link=a[u].link=v;
			}
		}
		last=u;
	}
	std::vector<int> cnt(s.size()+1),order(a.size());
	for(auto &v:a) ++cnt[v.len];
	std::partial_sum(cnt.begin(),cnt.end(),cnt.begin());
	for(int u=0;u<int(a.size());++u) order[--cnt[a[u].len]]=u;
	for(int i=int(order.size())-1;i>0;--i){
		int u=order[i];
		a[a[u].link].occ+=a[u].occ;
	}
	return a;
}
} // 命名空间 cp::seq

namespace cp{
inline auto String::build_sam() const{return seq::build_sam(s);}
} // 命名空间 cp
