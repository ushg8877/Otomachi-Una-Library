#ifndef OTOMACHI_GENERIC_SEMIRING_HPP
#define OTOMACHI_GENERIC_SEMIRING_HPP

namespace cp{

// 半环元素 S{} 为加法单位元。S::one() 为乘法单位元。S 只需提供 + 和 *。
// 普通整数、浮点、ModInt 可直接作元素，此时用 S(1) 作乘法单位元。
namespace semiring_detail{
template<class S>
auto one(int) -> decltype(S::one()){
	return S::one();
}

template<class S>
S one(long){
	return S(1);
}
} // 命名空间 semiring_detail

// 四种预设示例：
// ArithmeticSemiring<int> a(2), b(3);          // (a*b+a).value == 8
// MinPlus<int> u(7), v(3);                     // (u+v).value == 3, (u*v).value == 10
// MaxPlus<int> p(-5), q(2);                    // (p+q).value == 2, (p*q).value == -3
// BooleanSemiring x(true), y(false);           // (x+y).value == true, (x*y).value == false
template<class T>
struct ArithmeticSemiring{
	T value{};
	ArithmeticSemiring()=default;

	explicit ArithmeticSemiring(T x):value(std::move(x)){}

	static ArithmeticSemiring one(){return ArithmeticSemiring(T(1));}

	friend ArithmeticSemiring operator+(const ArithmeticSemiring &a,const ArithmeticSemiring &b){
		return ArithmeticSemiring(a.value+b.value);
	}

	friend ArithmeticSemiring operator*(const ArithmeticSemiring &a,const ArithmeticSemiring &b){
		return ArithmeticSemiring(a.value*b.value);
	}
};

// MinPlus 以 max() 代表 +inf；MaxPlus 以 lowest() 代表 -inf。
// 有限数值和有限路径的中间权和都须可表示，且不与保留值相等。
template<class T,bool Minimize>
struct TropicalSemiring{
	static constexpr T unreachable(){
		return Minimize?std::numeric_limits<T>::max():std::numeric_limits<T>::lowest();
	}

	T value=unreachable();
	TropicalSemiring()=default;

	explicit TropicalSemiring(T x):value(x){}

	static TropicalSemiring one(){return TropicalSemiring(T(0));}

	friend TropicalSemiring operator+(TropicalSemiring a,TropicalSemiring b){
		return (Minimize?b.value<a.value:a.value<b.value)?b:a;
	}

	friend TropicalSemiring operator*(TropicalSemiring a,TropicalSemiring b){
		if(a.value==unreachable()||b.value==unreachable()) return {};
		return TropicalSemiring(a.value+b.value);
	}
};
template<class T>
using MinPlus=TropicalSemiring<T,true>;
template<class T>
using MaxPlus=TropicalSemiring<T,false>;

struct BooleanSemiring{
	bool value=false;
	BooleanSemiring()=default;

	explicit BooleanSemiring(bool x):value(x){}

	static BooleanSemiring one(){return BooleanSemiring(true);}

	friend BooleanSemiring operator+(BooleanSemiring a,BooleanSemiring b){
		return BooleanSemiring(a.value||b.value);
	}

	friend BooleanSemiring operator*(BooleanSemiring a,BooleanSemiring b){
		return BooleanSemiring(a.value&&b.value);
	}
};

// 行列编号从 Base 起算，apply 输入和返回的向量均为紧凑的 N 项。
// N 个状态，a[i][j] 表示 i 到 j 的转移；先走 A 再走 B 为 A*B。
// 默认构造为单位矩阵。zero() 构造全零矩阵，适合由允许的转移填写。
// 作为线段树 Info 时，A+B 表示先 A 后 B 的转移复合，与 A*B 相同。
// 每次乘法 O(N^3)，定长数组无堆分配；pow(e) 返回恰好复合 e 次的结果。
// 例：using M=cp::Transition<cp::MinPlus<int>,2>; auto step=M::zero();
// step[0][1]=cp::MinPlus<int>(3); step[1][0]=cp::MinPlus<int>(2);
// auto round_trip=step.pow(2)[0][0].value; // 5
// 动态 DP（加上 range.hpp）：cp::SegTree<M> st(std::vector<M>{step,step});
// st.set(1,M{}); auto cost=st.query(0,1)[0][1].value; // 3
template<class S,std::size_t N,int Base=0>
class Transition{
	static_assert(Base==0||Base==1);
	using Row=std::array<S,N>;
	std::array<Row,N> data_{};

	// 从 1 编号时只对外暴露行视图；内部乘法仍直接访问紧凑数组。
	template<class T>
	struct RowView{
		T *ptr;
		T &operator[](std::size_t j) const{
			assert(Base<=j&&j-Base<N);
			return ptr[j-Base];
		}
	};

	struct Zero{};

	explicit Transition(Zero){}

public:
	Transition(){
		for(std::size_t i=0;i<N;++i) data_[i][i]=semiring_detail::one<S>(0);
	}

	static Transition zero(){return Transition(Zero{});}

	decltype(auto) operator[](std::size_t i){
		if constexpr(Base==0)
			return (data_[i]);
		else{
			assert(Base<=i&&i-Base<N);
			return RowView<S>{data_[i-Base].data()};
		}
	}

	decltype(auto) operator[](std::size_t i) const{
		if constexpr(Base==0)
			return (data_[i]);
		else{
			assert(Base<=i&&i-Base<N);
			return RowView<const S>{data_[i-Base].data()};
		}
	}

	friend Transition operator*(const Transition &a,const Transition &b){
		Transition c=zero();
		for(std::size_t i=0;i<N;++i)
			for(std::size_t k=0;k<N;++k){
				// 不可达状态对整行没有贡献。小矩阵交给编译器展开。
				if constexpr(N>=8&&std::is_same_v<S,BooleanSemiring>)
					if(!a.data_[i][k].value) continue;
				for(std::size_t j=0;j<N;++j) c.data_[i][j]=c.data_[i][j]+a.data_[i][k]*b.data_[k][j];
			}
		return c;
	}

	friend Transition operator+(const Transition &a,const Transition &b){return a*b;}

	// 右乘列向量，O(N²)。例：auto next=step.apply({S(0), S(1)});
	Row apply(const Row &v) const{
		Row ans{};
		for(std::size_t i=0;i<N;++i)
			for(std::size_t j=0;j<N;++j) ans[i]=ans[i]+data_[i][j]*v[j];
		return ans;
	}

	// 直接计算 A^e v，避免为累积结果额外维护一个 N×N 矩阵。
	Row apply_pow(unsigned long long e,Row v) const{
		Transition base=*this;
		while(e){
			if(e&1) v=base.apply(v);
			e>>=1;
			if(e) base=base*base;
		}
		return v;
	}

	Transition pow(unsigned long long e) const{
		if(!e) return {};
		Transition base=*this;
		while(!(e&1)){
			base=base*base;
			e>>=1;
		}
		Transition ans=base;
		while(e>>=1){
			base=base*base;
			if(e&1) ans=ans*base;
		}
		return ans;
	}
};

} // 命名空间 cp

#endif
