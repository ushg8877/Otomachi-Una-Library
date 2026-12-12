#ifndef OTOMACHI_BASIC_GCC_OPTIMIZE_CPP
#define OTOMACHI_BASIC_GCC_OPTIMIZE_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/basic/gcc-optimize.cpp
//
////////////////////////////////////////////////////////////////
// GCC / x86-64 竞赛卡常备忘。按段复制，不要整份开启。
// 默认可直接使用 basic/gcc-fast.cpp；这里只摘出需要的函数级优化示例。
// 示例默认关闭；把需要的 attribute 放到实际热点函数的定义前。
// 示例按全局 -O2/-O3、未开启 fast-math/额外 target 编译。
// optimize/target 不会自动传给它调用的所有函数，只改 main 不一定有用。
// 编译器认识 target != 运行机器支持 target；不支持可能 SIGILL / RE。
// 下例 n>=0，数组至少有 n 项；ull 为 unsigned long long。
// 先测 O3，再测展开、指令集；一次改一项，用真实数据计时。

#if 0
// 1. 通用起点：整数循环、枚举、连续数组扫描。
// 展开减少循环开销，但代码变大也可能变慢；可去掉 unroll-loops 对比。
__attribute__((optimize("O3","unroll-loops")))
ull sum_o3(const unsigned *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}

// 2. 数二进制 1：__builtin_popcountll，大量 bitset/count 类循环。
// 需要 POPCNT；它与 AVX2 是不同的特性。
__attribute__((optimize("O3"),target("popcnt")))
ull count_popcnt(const ull *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=__builtin_popcountll(a[i]);return ans;
}

// 3. AVX2：连续数组的整数加减、位运算等，偏好 256 位向量。
// 适合各项相对独立的循环；开了不代表任意 DP / 取模都能向量化。
__attribute__((optimize("O3","unroll-loops"),
	target("avx2,prefer-vector-width=256")))
void add_avx2(unsigned *a,const unsigned *b,int n){
	for(int i=0;i<n;i++)a[i]+=b[i];
}

// 4. 浮点计算：点积、矩阵、FFT 等可试 Ofast + AVX2 + FMA。
// Ofast 含 fast-math：允许重排浮点运算，NaN/Inf 等语义会改变。
// FMA 可合并乘加，舍入也会变；几何判定、FFT 精度必须重新对拍。
__attribute__((optimize("Ofast","unroll-loops"),target("avx2,fma")))
double dot_fast(const double *a,const double *b,int n){
	double ans=0;for(int i=0;i<n;i++)ans+=a[i]*b[i];return ans;
}

// 5. AVX-512：32/64 位数组运算，偏好 512 位向量。
// 只开所需扩展；512 只是偏好，不保证比 256 快或一定向量化。
// byte/short 常需 avx512bw，64 位整数乘法常需 avx512dq。
// avx512vl 提供不少 AVX-512 指令的 128/256 位形式。
__attribute__((optimize("O3"),
	target("avx512f,prefer-vector-width=512")))
void add_avx512(unsigned *a,const unsigned *b,int n){
	for(int i=0;i<n;i++)a[i]+=b[i];
}

// 6. 大量 64 位 popcount：支持时可让 GCC 生成向量 popcount。
// AVX512F 本身没有 VPOPCNTDQ；旧编译器也未必会自动向量化此循环。
__attribute__((optimize("O3"),
	target("avx512f,avx512vpopcntdq,popcnt,prefer-vector-width=512")))
ull count_avx512(const ull *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=__builtin_popcountll(a[i]);return ans;
}

// 7. 你遇到的组合：整套 Sapphire Rapids 指令集 + 512 位偏好。
// 适用于已确认兼容的评测机；只检查 avx512f 不足以保证兼容此 arch。
// 老 GCC 可能不认识 sapphirerapids；别把 CE 警告当作已开启。
__attribute__((optimize("Ofast","unroll-loops"),
	target("arch=sapphirerapids,prefer-vector-width=512")))
ull sum_sapphire(const unsigned *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}

// 8. 循环能向量化，但编译器认为不划算：可试 unlimited 成本模型。
// 不会消除真正的数据依赖；短循环可能反而变慢。
__attribute__((optimize("O3","vect-cost-model=unlimited"),target("avx2")))
ull sum_vector(const unsigned *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}

// 9. tune 只调整调度/成本模型，不像 arch 那样额外开放指令集。
// 仍要求 GCC 认识这个名字；可按评测 CPU 选择 haswell、znver3 等。
__attribute__((optimize("O3"),target("tune=sapphirerapids")))
ull sum_tune(const unsigned *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}

// 10. BMI2：压缩/展开 mask 指定的位，常用于状态压缩、子集编号。
// 此段需先 #include<immintrin.h>；不同 CPU 上指令速度差别可能很大。
// pext 按低位到高位收集；pdep 把 x 的低 popcount(mask) 位放回 mask。
__attribute__((target("bmi2")))
ull gather_bits(ull x,ull mask){return _pext_u64(x,mask);}
__attribute__((target("bmi2")))
ull scatter_bits(ull x,ull mask){return _pdep_u64(x,mask);}
// 仅需要位计数/低位操作时，也可单独试 target("bmi,lzcnt,popcnt")。
// __builtin_clzll(0) / __builtin_ctzll(0) 仍是未定义行为。

// 11. 连续一段函数都要开启：放在头文件之后，pop 恢复原选项。
// pragma 影响后面定义的函数；不要让它覆盖运行时 CPU 检测入口。
#pragma GCC push_options
#pragma GCC optimize("O3", "unroll-loops")
#pragma GCC target("avx2")
ull sum_block(const unsigned *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}
#pragma GCC pop_options

// 12. 只展开某个热点循环：4、8、16 分别试；0/1 阻止展开。
ull sum_unroll(const unsigned *a,int n){
	ull ans=0;
#pragma GCC unroll 8
	for(int i=0;i<n;i++)ans+=a[i];
	return ans;
}

// 13. ivdep：告诉 GCC 迭代之间不存在阻碍向量化的数据依赖。
// 下例要求 a,b 对应区间不重叠；别用于 a[i]+=a[i-1] 之类递推。
__attribute__((optimize("O3")))
void add_ivdep(unsigned *a,const unsigned *b,int n){
#pragma GCC ivdep
	for(int i=0;i<n;i++)a[i]+=b[i];
}

// 14. restrict + 对齐假设：避免别名检查，方便生成向量访存。
// 下例 a,b 不重叠，而且两个地址本来就必须是 64 字节对齐。
// assume_aligned 不会搬动内存；普通 vector 的 data() 不保证 64 对齐。
__attribute__((optimize("O3")))
void add_aligned(float *__restrict a,const float *__restrict b,int n){
	a=(float*)__builtin_assume_aligned(a,64);
	b=(const float*)__builtin_assume_aligned(b,64);
	for(int i=0;i<n;i++)a[i]+=b[i];
}

// 15. 强制内联很小且极频繁调用的函数；O2/O3 本来就常会内联。
// 别随手用于大函数、递归或跨 target 的函数，可能代码膨胀/编译失败。
inline __attribute__((always_inline)) unsigned next_hash(unsigned x){
	return x*1664525u+1013904223u;
}

// 16. 分支概率：仅在有明显冷热分支时给提示，不替代运行时预测。
// C++20 也可以写 if(n==0) [[unlikely]] return 0;
ull sum_expect(const unsigned *a,int n){
	if(__builtin_expect(n==0,0))return 0;
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}

// 17. 提前预取：地址已知的间接访问、批量查询；距离 16 需要实测。
// 连续扫描往往已有硬件预取，手动加可能变慢；id 中下标必须合法。
ull sum_prefetch(const unsigned *a,const int *id,int n){
	ull ans=0;
	for(int i=0;i<n;i++){
		if(i<n-16)__builtin_prefetch(a+id[i+16],0,1);
		ans+=a[id[i]];
	}
	return ans;
}

// 18. 大量 sqrt：不依赖 errno 时，可只开 no-math-errno。
// 比整套 Ofast 克制；此处不主动允许浮点重排，也不假设没有 NaN。
__attribute__((optimize("O3","no-math-errno")))
double sum_sqrt(const double *a,int n){
	double ans=0;for(int i=0;i<n;i++)ans+=sqrt(a[i]);return ans;
}

// 19. 不确定评测机指令集：函数局部 target + 运行时分发。
// 检测入口和备用实现不能全局开启 AVX2；正常 main 后无需手动 cpu_init。
__attribute__((optimize("O3"),target("avx2")))
ull sum_avx2(const unsigned *a,int n){
	ull ans=0;for(int i=0;i<n;i++)ans+=a[i];return ans;
}
ull sum_auto(const unsigned *a,int n){
	if(__builtin_cpu_supports("avx2"))return sum_avx2(a,n);
	return sum_o3(a,n);
}
// 多扩展版本逐项检查，例如 avx2 + fma 必须两项都支持。
// avx512vpopcntdq 版本要检查 avx512f、avx512vpopcntdq、popcnt。
#endif

// 额外选项：arch=haswell 常用于 AVX2 机器；arch=skylake-avx512
// 用于兼容其完整指令集的机器。两者都比单独 avx2/avx512f 要求更多。
// 能控制编译命令时可试 -O3 -flto；LTO 需要链接阶段配合。
// -march=native 依赖编译机，编译机和评测机不同就不能据此保证兼容。
// -funroll-all-loops、对所有函数强行内联，都不保证更快。
// -Ofast 不会让有符号溢出、越界、错误的 restrict 变成合法行为。
// 下面命令用于确认是否真的向量化，不是计时结果：
// g++ a.cpp -std=c++20 -O2 -S -fopt-info-vec-optimized -o a.s
// 在对应热点函数里检查 ymm/zmm、popcnt、vpopcnt 等指令。

// 编译器文档见 https://gcc.gnu.org/onlinedocs/gcc/
// 优化和目标属性见 Optimize-Options.html、x86-Function-Attributes.html、x86-Options.html。
// 函数和循环指令见 Function-Specific-Option-Pragmas.html、Loop-Specific-Pragmas.html。
// 指针及内建函数见 Restricted-Pointers.html、Other-Builtins.html、x86-Built-in-Functions.html。
// 启用 target 前请核对处理器指令集。Ofast 会改变浮点运算规则。

#endif
