"""Cross-architecture diff of this bench's two committed record trees.

`out/json/` is the aarch64-macos sweep (macos-arm64-a + macos-arm64-b); `out/json-linux-x86_64/`
is the same 22 cases from the earlier x86_64-linux run. Every gated metric and
every verdict is compared. Reads committed JSON only -- no solver, no network.

    python3 examples/bench_ausm_entropy_fix/xarch.py        # regenerates out/xarch.md

Both trees are committed precisely so this claim is re-checkable without a Mac.
"""
import json, glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "out", "json")                # aarch64-macos (the Mac sweep)
LIN  = os.path.join(HERE, "out", "json-linux-x86_64")   # x86_64-linux (the earlier run)
rows=[]
for f in sorted(glob.glob(os.path.join(LIN,"*.json"))):
    cid=os.path.basename(f)
    lin=json.load(open(f))
    macf=os.path.join(BASE,cid)
    if not os.path.exists(macf):
        rows.append((cid[:-5],"MISSING","","","")); continue
    mac=json.load(open(macf))
    keys=[k for k in ("err_max","jump_max","dmax","l1_rho") if k in lin]
    for k in keys:
        a,b=lin[k],mac[k]
        rel = 0.0 if a==b else (abs(a-b)/abs(a) if a else abs(a-b))
        rows.append((cid[:-5],k,f"{a:.13g}",f"{b:.13g}",
                     "BIT-IDENTICAL" if a==b else f"rel {rel:.3e}"))
    rows.append((cid[:-5],"verdict",lin.get("verdict"),mac.get("verdict"),
                 "same" if lin.get("verdict")==mac.get("verdict") else "DIFFERENT"))
w=[max(len(str(r[i])) for r in rows) for i in range(5)]
hdr=("case","metric","linux x86_64","mac aarch64","agreement")
print(" | ".join(h.ljust(w[i]) for i,h in enumerate(hdr)))
print("-+-".join("-"*w[i] for i in range(5)))
for r in rows:
    print(" | ".join(str(r[i]).ljust(w[i]) for i in range(5)))
ident=sum(1 for r in rows if r[4]=="BIT-IDENTICAL")
numeric=sum(1 for r in rows if r[1]!="verdict" and r[1]!="MISSING")
vsame=sum(1 for r in rows if r[1]=="verdict" and r[4]=="same")
vtot=sum(1 for r in rows if r[1]=="verdict")
print(f"\nnumeric metrics compared: {numeric}; bit-identical: {ident}")
print(f"verdicts: {vsame}/{vtot} identical")
