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

Rollback<int> rollback;

void set(){rollback.set();}

void save(int &x){rollback.save(x);}

int version(){return rollback.version();}

void roll_back(int t){rollback.roll_back(t);}

// 模板结束 data-structure/rollback-int.cpp
/////////////////////////
// 回滚前，已保存的元素必须保持地址不变。
// 同名的全局回滚接口只选一份。
