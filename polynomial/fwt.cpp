#ifndef OTOMACHI_POLYNOMIAL_FWT_CPP
#define OTOMACHI_POLYNOMIAL_FWT_CPP

//////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/polynomial/fwt.cpp
//
//////////////////////////////////////////////////////////////////
// 默认正变换，inverse=true 时做逆变换。长度须为正的二次幂。
// 支持 int、ll 或 mint。所有整数中间值须能用 T 表示。
namespace fwt_detail{
// 每层同样的蝶形结构，方向与操作在进入循环前选定。
template<class T,class Butterfly>
void transform(vector<T> &a,Butterfly op){
	assert(!a.empty()&&a.size()<=INT_MAX&&!(a.size()&(a.size()-1)));
	int n=a.size();
	for(int k=1;k<n;k<<=1)
		for(int i=0;i<n;i+=k<<1)
			for(int j=0;j<k;++j) op(a[i+j],a[i+j+k]);
}

// 只有模整数可以把除法换成乘逆元。大整数等自定义类型要逐层精确除以 2。
template<class T,class=void>
inline constexpr bool modular=false;
template<class T>
inline constexpr bool modular<T,std::void_t<decltype(T::mod()),decltype(std::declval<T>().inv())>> = true;

template<bool Inverse,class T>
void xor_step(T &x,T &y){
	if constexpr(is_integral_v<T>){
		using W=conditional_t<(sizeof(T)<=4),long long,__int128>;
		W u=W(x)+y,v=W(x)-y;
		if constexpr(Inverse){
			// 已知两项均为偶数，算术右移与精确除二等价。
			assert(u%2==0&&v%2==0);
			u>>=1;
			v>>=1;
		}
		assert(numeric_limits<T>::lowest()<=u&&u<=numeric_limits<T>::max());
		assert(numeric_limits<T>::lowest()<=v&&v<=numeric_limits<T>::max());
		x=T(u);
		y=T(v);
	} else{
		T a=x,b=y;
		x=a+b;
		y=a-b;
		if constexpr(Inverse&&is_floating_point_v<T>){
			x*=T(0.5);
			y*=T(0.5);
		} else if constexpr(Inverse&&!modular<T>){
			x=x/T(2);
			y=y/T(2);
		}
	}
}
} // 命名空间 fwt_detail

template<typename T>
void fwt_and(vector<T> &a,bool inverse=false){
	if(inverse)
		fwt_detail::transform(a,[](T &x,T &y){x-=y;});
	else
		fwt_detail::transform(a,[](T &x,T &y){x+=y;});
}

template<typename T>
void fwt_or(vector<T> &a,bool inverse=false){
	if(inverse)
		fwt_detail::transform(a,[](T &x,T &y){y-=x;});
	else
		fwt_detail::transform(a,[](T &x,T &y){y+=x;});
}

template<typename T>
void fwt_xor(vector<T> &a,bool inverse=false){
	if(inverse)
		fwt_detail::transform(a,[](T &x,T &y){fwt_detail::xor_step<true>(x,y);});
	else
		fwt_detail::transform(a,[](T &x,T &y){fwt_detail::xor_step<false>(x,y);});
	if constexpr(fwt_detail::modular<T>){
		if(inverse){
			T scale=T(1)/T(int(a.size()));
			for(T &x:a) x*=scale;
		}
	}
}

// 允许传自定义可逆变换：transform(a,false) 进行正变换，true 为逆变换。
// 输入长度补至最小的二次幂。例：conv_xor(vector<int>{1,2},{3,4}) 得到 {11,10}。
template<class T,class Transform>
vector<T> bit_convolution(vector<T> a,vector<T> b,Transform transform){
	if(a.empty()||b.empty()) return {};
	assert(max(a.size(),b.size())<=(1u<<30));
	int n=1;
	while(n<(int)max(a.size(),b.size())) n<<=1;
	a.resize(n);
	b.resize(n);
	transform(a,false);
	transform(b,false);
	for(int i=0;i<n;++i) a[i]*=b[i];
	transform(a,true);
	return a;
}

template<class T>
vector<T> conv_and(vector<T> a,vector<T> b){
	return bit_convolution(move(a),move(b),[](auto &v,bool inv){fwt_and(v,inv);});
}

template<class T>
vector<T> conv_or(vector<T> a,vector<T> b){
	return bit_convolution(move(a),move(b),[](auto &v,bool inv){fwt_or(v,inv);});
}

template<class T>
vector<T> conv_xor(vector<T> a,vector<T> b){
	return bit_convolution(move(a),move(b),[](auto &v,bool inv){fwt_xor(v,inv);});
}

// 整数中间值必须能用 T 表示。模整数的异或卷积要求 2 可逆。

#endif
