////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/gcc-qoj.cpp
//
////////////////////////////////////////////////////////////////
// QOJ: GCC 15.2.0, Xeon Platinum 8573C (Emerald Rapids).
// 默认参数含 -O2 -DONLINE_JUDGE；环境核对于 2026-11-05。
// https://qoj.ac/blog/qingyu/blog/221
// 粘在所有 #include 后、其余代码前；不需要 gcc-fast.cpp。
// 提交时生效，LOCAL 时关闭；ONLINE_JUDGE 不是 QOJ 专属宏。
// O3: 循环优化；unroll-loops: 循环展开；target: 指令集和向量宽度偏好。
// 浮点可尝试把 O3 改为 Ofast，允许重排运算，几何 / FFT 需重新对拍。
#if defined(ONLINE_JUDGE) && !defined(LOCAL) && defined(__GNUC__) && !defined(__clang__) &&                  \
    defined(__x86_64__)
#pragma GCC optimize("O3", "unroll-loops")
#pragma GCC target("arch=emeraldrapids,prefer-vector-width=512")
#endif
// end for basic/gcc-qoj.cpp
/////////////////////////
// !!!!! Only for QOJ's documented environment, not other OJs. !!!!
