#ifndef OTOMACHI_GENERIC_DIVIDE_FOLD_HPP
#define OTOMACHI_GENERIC_DIVIDE_FOLD_HPP

namespace cp{
// 左闭右闭 [l,r]，空区间返回 Info{}。每个叶子执行一次 leaf(i)，始终按左 + 右合并。
// auto sum=divide_fold(0,3,[](int i){ return i*i; }); // 0+1+4+9=14
// 栈深 O(log n)，分治时可用 lambda 捕获题目数据。
// 可指定结合运算和单位元，例如 divide_fold(0,3,leaf,std::multiplies<int>{},1)。
template<class Leaf,class Op=std::plus<>,class Info=std::decay_t<std::invoke_result_t<Leaf &,int &>>>
Info divide_fold(int l,int r,Leaf &&leaf,Op op={},Info identity={}){
	if(l>r) return identity;
	auto rec=[&](auto &&self,int lo,int hi) -> Info{
		if(lo==hi) return leaf(lo);
		if(lo+1==hi){
			Info left=leaf(lo);
			return op(std::move(left),Info(leaf(hi)));
		}
		int mid=int(lo+(static_cast<long long>(hi)-lo)/2);
		Info left=self(self,lo,mid);
		return op(std::move(left),self(self,mid+1,hi));
	};
	return rec(rec,l,r);
}
} // 命名空间 cp

#endif
