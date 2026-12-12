////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/gcc-fast.cpp
//
////////////////////////////////////////////////////////////////
// 粘在所有 #include 后、其余代码前，默认 O3 + 循环展开。
// LOCAL 时关闭；只影响后面定义的函数，不必改 solve / main。
// 确认评测机兼容 Sapphire Rapids 时，在本段前加 #define FAST512。
// FAST512 同时开启 Ofast：浮点允许重排，几何 / FFT 要重新对拍。
#if defined(__GNUC__) && !defined(__clang__) && !defined(LOCAL)
#if defined(FAST512) && defined(__x86_64__)
#pragma GCC optimize("Ofast", "unroll-loops")
#pragma GCC target("arch=sapphirerapids,prefer-vector-width=512")
#else
#pragma GCC optimize("O3", "unroll-loops")
#endif
#endif
// end for basic/gcc-fast.cpp
/////////////////////////
// !!!!! FAST512 requires a compatible CPU and GCC; it changes FP rules. !!!!
