"""以 basic/template.cpp 为底稿，将算法及依赖拼成单个源文件。"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = "basic/template.cpp"
# 已迁移的旧路径按原功能解析。
ALIASES = json.loads((ROOT / "tools/paths.json").read_text(encoding="utf-8"))
DEPENDENCIES = {
    "data-structure/disjoint-set-rollback.cpp": ["data-structure/rollback-int.cpp"],
    "data-structure/ordered-disjoint-interval-tree-fast.cpp": ["data-structure/fast-set.cpp"],
    "math/big-decimal.cpp": ["math/big-int.cpp"],
    "math/matrix.cpp": ["math/gaussian-elimination.cpp"],
    "math/partisan-game.cpp": ["math/big-int.cpp"],
    "number-theory/stern-brocot.cpp": ["math/rational.cpp"],
    "string/runs.cpp": ["string/suffix-array.cpp"],
    "string/suffix-array.cpp": ["data-structure/linear-rmq.cpp"],
    "tree/centroid-decomposition.cpp": ["tree/heavy-light-decomposition.cpp"],
    "tree/divide-combine-tree.cpp": ["data-structure/linear-rmq.cpp"],
    "tree/virtual-tree.cpp": ["tree/heavy-light-decomposition.cpp"],
}
INCLUDE = re.compile(r'^\s*#\s*include\s*"([^"]+)"\s*$')


def select_extensions(code, seen):
    """先收齐传递依赖，再按组保留类内声明，避免结果依赖用户传入的次序。"""
    if "// 扩展 " not in code:
        return code
    keep = True
    out = []
    for line in code.splitlines():
        mark = line.strip()
        if re.fullmatch(r"// 扩展(?: [\w./-]+\.(?:cpp|hpp|h))+", mark):
            keep = not seen.isdisjoint(mark.split()[2:])
        elif mark == "// 扩展结束":
            keep = True
        elif keep:
            out.append(line)
    return "\n".join(out) + "\n"


def assemble(modules, *, fragment=False, after=(), keep_interfaces=False):
    """从模板库根目录解析路径，每个依赖只加入一次。"""
    modules = list(modules)
    if modules == ["gen/gen.cpp"] and not after:
        code = (ROOT / "gen/gen.cpp").read_text(encoding="utf-8")
        engine = (ROOT / "gen/basic.hpp").read_text(encoding="utf-8").replace("#pragma once", "")
        return code.replace('#include "basic.hpp"', engine)
    seen = set()
    parts = []

    def add(path):
        name = path.resolve().relative_to(ROOT).as_posix()
        name = ALIASES.get(name, name)
        path = ROOT / name
        if name in seen or name == BASE:
            return
        if path.suffix not in {".cpp", ".hpp", ".h"} or name.startswith("manual/"):
            raise ValueError(f"请选择竞赛模板，无法使用 {name}")
        seen.add(name)
        for dep in DEPENDENCIES.get(name, ()):
            add(ROOT / dep)
        body = []
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            match = INCLUDE.fullmatch(line)
            if match:
                add(path.parent / match[1])
            elif line.strip() != "#pragma once":
                body.append(line)
        parts.append(f"// {name}\n" + "\n".join(body).strip() + "\n")

    # 先解析已粘贴部分。之后追加的代码只需带上尚未出现的依赖。
    for module in after:
        add(ROOT / module)
    previous = seen.copy()
    parts.clear()
    for module in modules:
        add(ROOT / module)
    if "generic/examples.cpp" in seen or "gen/gen.cpp" in seen:
        raise ValueError("请单独编译示例程序或生成器")
    base = (ROOT / BASE).read_text(encoding="utf-8-sig")
    if any(p.startswith("polynomial/") and "-fast" in p for p in seen - previous):
        if fragment or after:
            parts.insert(0, "#include <immintrin.h>")
        base = re.sub(r'(#include\s*<bits/stdc\+\+\.h>)', r'\1\n#include <immintrin.h>', base, count=1)
    # 避免旧的全局素数表与 Pollard-Rho 中的 is_prime(n) 重名。
    if "number-theory/linear-sieve.cpp" in seen and seen.intersection({
        "number-theory/pollard-rho.cpp", "math/mod-int.cpp", "math/dynamic-mod-int.cpp",
    }):
        if "number-theory/linear-sieve.cpp" in previous:
            if not previous.intersection({"number-theory/pollard-rho.cpp", "math/mod-int.cpp", "math/dynamic-mod-int.cpp"}):
                raise ValueError("请在已贴的线性筛前定义 LINEAR_SIEVE_NO_GLOBALS，或一次拼接所有模块")
        else:
            parts.insert(0, "#define LINEAR_SIEVE_NO_GLOBALS")
    if fragment or after:
        return "\n".join(parts)

    if not keep_interfaces:
        parts = [select_extensions(part, seen) for part in parts]
    split = base.index("int main(")
    return "\n".join([base[:split].rstrip() + "\n", *parts, base[split:]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modules", nargs="+", help="相对于模板库根目录的文件路径")
    parser.add_argument("-o", "--output", type=Path, help="新建输出文件，默认写入标准输出")
    parser.add_argument("--fragment", action="store_true", help="只输出可粘贴的片段，保留全部接口声明")
    parser.add_argument("--after", action="append", default=[], help="跳过已粘贴的模块及其依赖，可重复，会启用片段模式")
    parser.add_argument("--keep-interfaces", action="store_true", help="保留基础类中的所有可选接口，方便继续追加实现")
    args = parser.parse_args()
    try:
        code = assemble(args.modules, fragment=args.fragment, after=args.after, keep_interfaces=args.keep_interfaces)
        if args.output:
            with args.output.open("x", encoding="utf-8") as out:
                out.write(code)
        else:
            sys.stdout.buffer.write(code.encode("utf-8"))
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
