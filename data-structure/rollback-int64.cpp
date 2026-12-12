#ifndef OTOMACHI_DATA_STRUCTURE_ROLLBACK_INT64_CPP
#define OTOMACHI_DATA_STRUCTURE_ROLLBACK_INT64_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/rollback-int64.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=int,typename type1=ll>
struct Rollback2{
	static_assert(!is_same_v<type,type1>);
	vector<pair<type *,type>> buf;
	vector<pair<type1 *,type1>> buf1;
	int saved_ele=0;
	vector<char> R=vector<char>(1);

	void set(){
		saved_ele=0;
		buf.clear();
		buf1.clear();
		R.assign(1,false);
	}

	// 两种类型共用同一套版本号。
	void save(type &x){
		assert(saved_ele<INT_MAX);
		buf.emplace_back(&x,x);
		R.push_back(false);
		++saved_ele;
	}

	void save(type1 &x){
		assert(saved_ele<INT_MAX);
		buf1.emplace_back(&x,x);
		R.push_back(true);
		++saved_ele;
	}

	int version() const{return saved_ele;}

	void roll_back(int t){
		assert(0<=t&&t<=version());
		while(saved_ele>t){
			if(R[saved_ele]){
				auto &[address,old]=buf1.back();
				*address=move(old);
				buf1.pop_back();
			} else{
				auto &[address,old]=buf.back();
				*address=move(old);
				buf.pop_back();
			}
			--saved_ele;
		}
		// 版本类型表只需在整次回滚结束时截断一次。
		R.resize(size_t(t)+1);
	}
};

// 回滚前，已保存的元素必须保持地址不变。
namespace rollback_int64{
inline Rollback2<int,ll> rollback;

inline void set(){rollback.set();}

inline void save(int &x){rollback.save(x);}

inline void save(ll &x){rollback.save(x);}

inline int version(){return rollback.version();}

inline void roll_back(int t){rollback.roll_back(t);}
} // 命名空间 rollback_int64

// 旧接口指向先引入的版本。清空时用 rollback.set()，避免与 std::set 重名。
#ifndef OTOMACHI_ROLLBACK_ALIAS
#define OTOMACHI_ROLLBACK_ALIAS
using rollback_int64::roll_back;
using rollback_int64::rollback;
using rollback_int64::save;
using rollback_int64::version;
#endif

// 模板结束 data-structure/rollback-int64.cpp
/////////////////////////

#endif
