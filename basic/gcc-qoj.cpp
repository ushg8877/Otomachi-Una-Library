#ifndef OTOMACHI_BASIC_GCC_QOJ_CPP
#define OTOMACHI_BASIC_GCC_QOJ_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/gcc-qoj.cpp
//
////////////////////////////////////////////////////////////////
// QOJ 公布的环境为 GCC 15.2.0，处理器为至强铂金 8573C。
// 默认参数含 -O2 -DONLINE_JUDGE；依据 2026 年 6 月更新的环境说明。
// 环境说明见 https://qoj.ac/blog/qingyu/blogs/221
// 粘在所有 #include 后、其余代码前；不需要 gcc-fast.cpp。
// 提交时生效，LOCAL 时关闭；ONLINE_JUDGE 不是 QOJ 专属宏。
// O3: 循环优化；unroll-loops: 循环展开；target: 指令集和向量宽度偏好。
// 浮点可尝试把 O3 改为 Ofast，允许重排运算，几何 / FFT 需重新对拍。
#if defined(ONLINE_JUDGE) && !defined(LOCAL) && defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)
#pragma GCC optimize("O3", "unroll-loops")
#pragma GCC target("arch=emeraldrapids,prefer-vector-width=512")
#endif
// 仅适用于上述 QOJ 环境，换评测机前请重新核对。

#endif
