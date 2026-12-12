#pragma once
#include "tree-path.hpp"

namespace cp{
// 动态树形 DP。每个点的转移为 M，沿重链自上向下的转移积写作 a+b。
// 常用 M=Transition<MaxPlus<long long>,2>，M{} 是单位矩阵。
// add_light(parent_matrix,parent,child,old,now) 更新一个轻儿子的贡献；
// 初建时 old==nullptr。若问题的轻儿子贡献不能直接求差，可在回调中维护 multiset。
// 构造时传入每点尚未合并轻儿子的矩阵。edit 修改含轻儿子贡献的本地矩阵。
// 例：generic/examples.cpp 的 tree_dp_example 是动态带权独立集，包含构造、改权与查询。
template<class M,class LightUpdate>
class TreeDP{
	TreeLayout t_;
	std::vector<M> local_;
	LightUpdate light_;

	// 每条重链各建一棵满二叉树，所有链顺次存入同一数组。链根直接给出整链转移积。
	struct Chain{
		std::size_t start=0,base=1;
	};

	std::vector<Chain> chain_;
	std::vector<M> tree_;

	void pull(std::size_t start,std::size_t i){tree_[start+i]=tree_[start+2*i]+tree_[start+2*i+1];}

public:
	TreeDP(TreeLayout t,std::vector<M> local,LightUpdate update)
	    :t_(std::move(t)),local_(std::move(local)),light_(std::move(update)),chain_(t_.n){
		if(static_cast<int>(local_.size())!=t_.n) throw std::invalid_argument("one transition per vertex");
		std::size_t total=0;
		for(int h:t_.order){
			if(h!=t_.top[h]) continue;
			auto &c=chain_[h];
			c.start=total;
			while(c.base<std::size_t(t_.chain_end[h]-t_.dfn[h]+1)) c.base*=2;
			total+=2*c.base;
		}
		tree_.resize(total);
		// 倒序建链，保证每个点的轻儿子贡献已并入本地转移。
		for(auto it=t_.order.rbegin();it!=t_.order.rend();++it){
			int u=*it,h=t_.top[u];
			auto [start,base]=chain_[h];
			tree_[start+base+(t_.dfn[u]-t_.dfn[h])]=local_[u];
			if(h!=u) continue;
			for(auto i=base-1;i;--i) pull(start,i);
			int p=t_.parent[h];
			if(p!=-1){
				M value=tree_[start+1];
				light_(local_[p],p,h,static_cast<const M *>(nullptr),value);
			}
		}
	}

	// 从 u 到本链末尾是一个后缀。从叶子上行，仅在经过左儿子时追加右兄弟。
	M query(int u) const{
		int h=t_.top.at(u);
		auto [start,base]=chain_[h];
		if(u==h) return tree_[start+1];
		auto i=base+(t_.dfn[u]-t_.dfn[h]);
		M ans=tree_[start+i];
		while(i>1){
			if(!(i&1)) ans=ans+tree_[start+i+1];
			i/=2;
		}
		return ans;
	}

	// 仅更新经过的重链。O(log² n) 次矩阵合并、O(log n) 次轻儿子贡献替换。
	template<class Edit>
	void modify(int u,Edit edit){
		edit(local_.at(u));
		for(;;){
			int h=t_.top[u],p=t_.parent[h];
			auto [start,base]=chain_[h];
			M old=tree_[start+1];
			auto i=base+(t_.dfn[u]-t_.dfn[h]);
			tree_[start+i]=local_[u];
			for(i/=2;i;i/=2) pull(start,i);
			if(p==-1) break;
			M now=tree_[start+1];
			light_(local_[p],p,h, &old,now);
			u=p;
		}
	}
};
} // 命名空间 cp
