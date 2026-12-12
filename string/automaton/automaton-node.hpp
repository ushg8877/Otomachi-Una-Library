#pragma once
// 后缀自动机和回文树共用节点。根的约定分别见两个实现。
namespace cp::seq{
template<class T>
struct AutomatonNode{
	std::map<T,int> next;
	int link=-1,len=0,occ=0,first_end=-1;
};
} // 命名空间 cp::seq
