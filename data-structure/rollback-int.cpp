#ifndef OTOMACHI_DATA_STRUCTURE_ROLLBACK_INT_CPP
#define OTOMACHI_DATA_STRUCTURE_ROLLBACK_INT_CPP

////////////////////////////////////////////////////////////////
//
// https://github.com/ushg8877/Otomachi-Una-Library
// blob/main/data-structure/rollback-int.cpp
//
////////////////////////////////////////////////////////////////
template<typename type=int>
struct Rollback{
	vector<pair<type *,type>> buf;

	void set(){buf.clear();}

	void save(type &x){buf.emplace_back(&x,x);}

	int version() const{
		assert(buf.size()<=INT_MAX);
		return int(buf.size());
	}

	void roll_back(int t){
		assert(0<=t&&t<=version());
		while(buf.size()>size_t(t)){
			auto &[address,old]=buf.back();
			*address=move(old);
			buf.pop_back();
		}
	}
};

// 回滚前，已保存的元素必须保持地址不变。
namespace rollback_int{
inline Rollback<int> rollback;

inline void set(){rollback.set();}

inline void save(int &x){rollback.save(x);}

inline int version(){return rollback.version();}

inline void roll_back(int t){rollback.roll_back(t);}
} // 命名空间 rollback_int

// 旧接口指向先引入的版本。清空时用 rollback.set()，避免与 std::set 重名。
#ifndef OTOMACHI_ROLLBACK_ALIAS
#define OTOMACHI_ROLLBACK_ALIAS
using rollback_int::roll_back;
using rollback_int::rollback;
using rollback_int::save;
using rollback_int::version;
#endif

// 模板结束 data-structure/rollback-int.cpp
/////////////////////////

#endif
