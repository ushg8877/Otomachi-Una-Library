"""把比赛底稿、各份算法和 Linux 构建配置打成可直接安装的 Sublime Text 包。"""
import argparse
import re
from pathlib import Path
from xml.sax.saxutils import escape
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import assemble


def snippet(path, trigger):
    code = path.read_text(encoding="utf-8")
    # 代码片段有自己的转义规则。先保护源代码，再插入唯一的光标位置。
    code = code.replace("\\", "\\\\").replace("$", "\\$")
    if trigger == "una":
        mark = "\n\treturn 0;\n}"
        assert code.count(mark) == 1
        code = code.replace(mark, "\n\t$0\n" + mark)
    return (
        "<snippet>\n"
        f"<content>{escape(code)}</content>\n"
        f"<tabTrigger>{trigger}</tabTrigger>\n"
        "<scope>source.c++ - comment - string</scope>\n"
        f"<description>{escape(path.relative_to(assemble.ROOT).as_posix())}</description>\n"
        "</snippet>\n"
    )


def build(output):
    paths = list(assemble.templates())
    names = set()
    with ZipFile(output, "w") as package:
        def add(name, body):
            package.writestr(ZipInfo(name), body, compress_type=ZIP_DEFLATED)

        config = Path(__file__).parent / "sublime" / "Otomachi Linux.sublime-build"
        add(config.name, config.read_bytes())
        for path in paths:
            name = path.relative_to(assemble.ROOT).as_posix()
            trigger = "una" if name == assemble.BASE else "una_" + re.sub(r"[^a-z0-9]", "_", name.lower().rsplit(".", 1)[0])
            if trigger in names:
                trigger += "_" + path.suffix[1:]
            if trigger in names:
                raise ValueError("片段重名 " + name)
            names.add(trigger)
            add("snippets/" + trigger + ".sublime-snippet", snippet(path, trigger))
    print(f"{output}  共 {len(names)} 份代码片段")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, default=Path("Otomachi.sublime-package"))
    build(parser.parse_args().output)
