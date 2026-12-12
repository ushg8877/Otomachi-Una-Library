"""在仓库的 clang-format 规则上收紧竞赛代码的空格。只写入命令行指定的文件。"""

import argparse
import re
import subprocess
from pathlib import Path

# 保留字符串、字符、注释和多字符运算符。相邻记号若会粘成新记号，则保留原空格。
TOKEN = re.compile(
    r"""//.*|/\*.*?\*/|(?:u8|[uUL])?"(?:\\.|[^"\\])*"|(?:u8|[uUL])?'(?:\\.|[^'\\])*'|"""
    r"""\d(?:[\w.']|(?<=[eEpP])[+-])*|[a-zA-Z_]\w*|>>=|<<=|<=>|->\*|\.\.\.|"""
    r"""::|\+\+|--|&&|\|\||->|\.\*|<<|>>|##|<:|:>|<%|%>|%:|[!%^&*+\-/|<>=]=|[^\s]"""
)
BINARY = set("= + - * / % ^ & | < > << >> && || == != <= >= += -= *= /= %= ^= &= |= <<= >>= ? :".split())
KEEP_AFTER = set("return throw co_return operator case new delete".split())


def tight(line):
    if line.lstrip().startswith("#"):
        return line.replace("#include <bits/stdc++.h>", "#include<bits/stdc++.h>")
    tokens = list(TOKEN.finditer(line))
    if not tokens:
        return line
    parts = [line[:tokens[0].end()]]
    for a, b in zip(tokens, tokens[1:]):
        gap = line[a.end():b.start()]
        x, y = a[0], b[0]
        if gap and not y.startswith(("//", "/*")):
            close = x in BINARY or y in BINARY or x in (",", ";", "{") or y in ("{", "}")
            if x in KEEP_AFTER or (x not in BINARY - {">", ">>"} and y in ("&", "*", "&&") and line[b.end():b.end()+1] != " "):
                close = False
            if x in (">", ">>") and (y[0].isalnum() or y[0] == "_") and (a.start() == 0 or line[a.start()-1] != " "):
                close = False
            if x == "=" and line[:a.start()].endswith(("> ", ">> ")):
                close = False
            if (x in ("<", ">") and y == ">") or (x in ("+", "-", "&") and y.startswith(x)):
                close = False
            if close and TOKEN.findall(x + y) == [x, y]:
                gap = ""
        parts.extend((gap, y))
    return "".join(parts)


def compact(source):
    lines = []
    block = continued = False
    for line in source.splitlines():
        skip = block or continued or "/*" in line
        if "/*" in line:
            block = True
        if "*/" in line:
            block = False
        continued = line.endswith("\\")
        lines.append(line if skip else tight(line))
    result = "\n".join(lines) + "\n"
    return re.sub(r"(?m)^#define cerr[ \t]+\\\n\s*for\(; false;\) cerr$", "#define cerr for(;false;) cerr", result)


def format_one(path):
    if path.suffix not in (".cpp", ".hpp", ".h", ".inc"):
        raise ValueError(f"需要 C++ 模板文件 {path}")
    source = path.read_text(encoding="utf-8")
    if re.search(r'R"[^\s()\\]{0,16}\(', source):
        raise ValueError(f"含原始字符串，跳过自动排版 {path}")
    formatted = subprocess.check_output(["clang-format", str(path)]).decode("utf-8").replace("\r\n", "\n")
    result = compact(formatted)
    if TOKEN.findall(formatted.replace("\\\n", "")) != TOKEN.findall(result.replace("\\\n", "")):
        raise ValueError(f"记号发生变化，未写入 {path}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--check", action="store_true", help="只检查，不写入文件")
    args = parser.parse_args()
    changed = False
    for path in args.files:
        result = format_one(path)
        if path.read_text(encoding="utf-8") != result:
            if args.check:
                print(path)
            else:
                path.write_bytes(result.encode("utf-8"))
            changed = True
    if args.check and changed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
