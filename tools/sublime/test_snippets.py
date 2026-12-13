"""仅在 Linux 测试机的临时编辑器配置中运行，不打入用户安装包。"""
import json
import os
from pathlib import Path
import traceback
from xml.etree import ElementTree

import sublime


def verify():
    root = Path(os.environ["UNA_TEST_ROOT"])
    work = Path(os.environ["UNA_TEST_WORK"])
    try:
        window = sublime.active_window()
        snippets = sorted(p for p in sublime.find_resources("*.sublime-snippet")
                          if p.startswith("Packages/Otomachi/"))
        if not snippets or not window:
            sublime.set_timeout(verify, 500)
            return
        result = {"version": sublime.version(), "count": len(snippets)}
        for resource in snippets:
            xml = ElementTree.fromstring(sublime.load_resource(resource))
            name = xml.findtext("description")
            text = (root / name).read_text(encoding="utf-8")
            view = window.new_file()
            view.set_scratch(True)
            view.assign_syntax("Packages/C++/C++.sublime-syntax")
            view.settings().set("translate_tabs_to_spaces", False)
            view.settings().set("auto_indent", False)
            view.run_command("insert_snippet", {"name": resource})
            actual = view.substr(sublime.Region(0, view.size()))
            if name == "basic/template.cpp":
                text = text.replace("\n\treturn 0;\n}", "\n\t\n\n\treturn 0;\n}")
                scope = view.scope_name(actual.index("main()"))
                assert "entity.name.function" in scope and "string." not in scope, scope
                result["main"] = scope
                result["cursor"] = view.rowcol(view.sel()[0].begin())
                file = work / "测试 abc.cpp"
                file.write_bytes(actual.encode("utf-8"))
                config = sublime.load_resource("Packages/Otomachi/Otomachi Linux.sublime-build")
                config = sublime.decode_value(config)
                result["cmd"] = [sublime.expand_variables(build["cmd"], {"file": str(file)})
                                 for build in [config] + config["variants"]]
            if actual.rstrip() != text.rstrip():
                i = next((i for i, (a, b) in enumerate(zip(actual, text)) if a != b), min(len(actual), len(text)))
                raise ValueError((name, i, actual[i:i + 60], text[i:i + 60]))
            view.close()
        assert "main" in result
        (work / "result.json").write_text(json.dumps(result, ensure_ascii=False), encoding="utf-8")
    except Exception:
        (work / "failure.txt").write_text(traceback.format_exc(), encoding="utf-8")
    sublime.run_command("exit")


def plugin_loaded():
    if os.environ.get("UNA_TEST_WORK") and os.environ.get("UNA_TEST_ROOT"):
        sublime.set_timeout(verify, 1000)
