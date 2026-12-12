#ifndef OTOMACHI_SEQUENCE_INVERSION_COUNT_CPP
#define OTOMACHI_SEQUENCE_INVERSION_COUNT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/sequence/inversion-count.cpp
//
////////////////////////////////////////////////////////////////
// 统计 i<j 且 a[i]>a[j] 的逆序对，时间 O(n log n)。
template<typename T,class Compare=less<>>
ll inv_count(vector<T> a,Compare before={}){
	assert(a.size()<=INT_MAX);
	if(is_sorted(a.begin(),a.end(),before)) return 0;
	vector<T> b;
	b.reserve(a.size()/2);
	auto solve=[&](auto &self,int l,int r) -> ll{
		if(r-l<=16){
			ll ans=0;
			for(int i=l+1;i<r;i++)
				if(before(a[i],a[i-1])){
					T x=move(a[i]);
					int j=i;
					do{
						a[j]=move(a[j-1]);
						j--;
					} while(j>l&&before(x,a[j-1]));
					a[j]=move(x);
					ans+=i-j;
				}
			return ans;
		}
		int m=l+(r-l)/2;
		ll ans=self(self,l,m)+self(self,m,r);
		if(!before(a[m],a[m-1])) return ans;
		b.assign(make_move_iterator(a.begin()+l),make_move_iterator(a.begin()+m));
		int i=0,j=m,k=l;
		if constexpr(is_arithmetic_v<T>&&!is_same_v<T,bool>){
			// 普通数值用条件选择，避免乱序输入下每次归并都发生不可预测的分支。
			while(i<m-l&&j<r){
				bool right=before(a[j],b[i]);
				a[k++]=right?a[j]:b[i];
				ans+=(m-l-i)&-int(right);
				i+=!right;
				j+=right;
			}
		} else
			while(i<m-l&&j<r){
				if(before(a[j],b[i])){
					a[k++]=move(a[j++]);
					ans+=m-l-i;
				} else
					a[k++]=move(b[i++]);
			}
		move(b.begin()+i,b.end(),a.begin()+k);
		return ans;
	};
	return solve(solve,0,a.size());
}

#endif
