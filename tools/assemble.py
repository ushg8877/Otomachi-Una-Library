"""直接复制各文件即可做题。此工具用于按需裁剪、导出以及维护内嵌的公共代码。"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = "basic/template.cpp"
PROGRAMS = {"gen/gen.cpp", "generic/examples.cpp"}
ALIASES = json.loads((ROOT / "tools/paths.json").read_text(encoding="utf-8"))
DEPENDENCIES = "// 已内嵌 "
EXTENSION = re.compile(r"// 扩展(?: [\w./-]+\.(?:cpp|hpp|h))+")


def guard(name):
    return "OTOMACHI_" + re.sub("[^A-Z0-9]", "_", name.upper())


def resolve(name):
    path = (ROOT / name).resolve().relative_to(ROOT).as_posix()
    path = ALIASES.get(path, path)
    if not path.endswith((".cpp", ".hpp", ".h")) or path.startswith(("manual/", "tools/")):
        raise ValueError(f"请选择竞赛模板，无法使用 {name}")
    return path


def source(name):
    """只从文件末尾读取本身的实现，忽略前面内嵌的依赖副本。"""
    text = (ROOT / name).read_text(encoding="utf-8-sig")
    if not text.startswith(DEPENDENCIES):
        return [], text
    deps = text.splitlines()[0][len(DEPENDENCIES):].split()
    marker = "#ifndef " + guard(name) + "\n"
    _, found, body = text.rpartition(marker)
    if not found:
        raise ValueError(f"{name} 缺少自己的代码段 {marker.strip()}")
    return deps, found + body


def collect(modules, after=()):
    """拓扑排序。先遍历已经贴过的部分，第二遍只输出还缺少的实现。"""
    seen, visiting, parts = set(), set(), {}

    def add(module):
        name = resolve(module)
        if name == BASE or name in seen:
            return
        if name in visiting:
            raise ValueError("出现循环依赖 " + name)
        visiting.add(name)
        deps, body = source(name)
        for dep in deps:
            add(dep)
        visiting.remove(name)
        seen.add(name)
        parts[name] = body

    for module in after:
        add(module)
    parts.clear()
    for module in modules:
        add(module)
    return seen, parts


def select_extensions(code, seen):
    """生成提交版时按组裁掉没有选中的接口声明。"""
    if "// 扩展 " not in code:
        return code
    keep = True
    out = []
    for line in code.splitlines():
        mark = line.strip()
        if EXTENSION.fullmatch(mark):
            keep = not seen.isdisjoint(mark.split()[2:])
        elif mark == "// 扩展结束":
            keep = True
        elif keep:
            out.append(line)
    return "\n".join(out) + "\n"


def assemble(modules, *, fragment=False, after=(), keep_interfaces=False):
    """用比赛底稿拼接，或只输出能够继续追加的片段。"""
    modules = [resolve(m) for m in modules]
    seen, parts = collect(modules, after)
    if fragment or after:
        return "\n".join(parts.values())
    if len(modules) == 1 and modules[0] in PROGRAMS:
        return (ROOT / modules[0]).read_text(encoding="utf-8")
    base = (ROOT / BASE).read_text(encoding="utf-8")
    simd = "data-structure/hash-map.cpp" in seen or any(m.startswith("polynomial/") and "-fast" in m for m in seen)
    if not keep_interfaces and not simd:
        base = base.replace("#if defined(__i386__) || defined(__x86_64__)\n#include<immintrin.h>\n#endif\n", "")
    code = list(parts.values())
    if not keep_interfaces:
        code = [select_extensions(body, seen) for body in code]
    split = base.index("int main(")
    return "\n".join([base[:split].rstrip() + "\n", *code, base[split:]])


def render(name):
    """公共代码来自其原文件，整份复制时用同一组宏防止重复定义。"""
    deps, body = source(name)
    if not deps:
        return body
    prefix = DEPENDENCIES + " ".join(deps) + "\n"
    if name in PROGRAMS:
        prefix += "#include<bits/stdc++.h>\n"
    _, parts = collect([name])
    return prefix + "\n" + "\n".join(parts.values())


def templates():
    """枚举可以单独粘贴的源文件，不包含手册快照和测试程序。"""
    folders = "algorithm basic data-structure gen generic geometry graph math number-theory polynomial sequence string tree"
    for folder in folders.split():
        for path in sorted((ROOT / folder).rglob("*")):
            if path.suffix in (".cpp", ".h", ".hpp"):
                yield path


def sync(check):
    changes = {}
    for path in templates():
        name = path.relative_to(ROOT).as_posix()
        expected = render(name)
        if path.read_text(encoding="utf-8") != expected:
            changes[path] = expected
    for path, text in changes.items():
        print(path.relative_to(ROOT).as_posix())
        if not check:
            path.write_bytes(text.encode("utf-8"))
    if check and changes:
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modules", nargs="*", help="相对于模板库根目录的文件路径")
    parser.add_argument("-o", "--output", type=Path, help="新建输出文件，默认写入标准输出")
    parser.add_argument("--fragment", action="store_true", help="只输出可粘贴的片段，保留全部接口声明")
    parser.add_argument("--after", action="append", default=[], help="跳过已粘贴的模块及其依赖，可重复")
    parser.add_argument("--keep-interfaces", action="store_true", help="保留全部声明，方便继续追加实现")
    choices = parser.add_mutually_exclusive_group()
    choices.add_argument("--sync", action="store_true", help="用各原文件的实现更新内嵌代码")
    choices.add_argument("--check", action="store_true", help="只检查各份依赖与原文件是否一致")
    args = parser.parse_args()
    try:
        if args.sync or args.check:
            if args.modules or args.after or args.output or args.fragment or args.keep_interfaces:
                parser.error("同步或检查不能同时指定拼接选项")
            return sync(args.check)
        if not args.modules:
            parser.error("请指定模板路径")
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
