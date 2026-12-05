import re
src = open("validation/collect.py", encoding="utf-8").read()
helpers = src[src.index("# ---------------------------------------------------------------- TOML subset"):src.index("def mini_parse(")]
head = open(".scratch/collect_head.py", encoding="utf-8").read()
tail = open(".scratch/collect_tail.py", encoding="utf-8").read()
open("validation/collect.py", "w", encoding="utf-8").write(head + helpers + tail)
print("written", len((head+helpers+tail).split(chr(10))), "lines")
