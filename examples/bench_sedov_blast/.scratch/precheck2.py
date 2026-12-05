import json, glob
LAM = {1.0:0.956224448, 1.1:0.956439603}
R2 = [(0.25,0.3749969380412562),(0.50,0.5303257556263278),(0.75,0.649513749370214),(1.00,0.7499938760825124)]
def mw(rc, rho, floor):
    num=den=0.0; rlo=None; rhi=None
    for r,v in zip(rc,rho):
        if v is None or v!=v: continue
        if v < floor: continue
        w=(v-1.0)*r
        num+=w*r; den+=w
        rlo=r if rlo is None else min(rlo,r); rhi=r if rhi is None else max(rhi,r)
    return (num/den if den>0 else float('nan')), rlo, rhi
for f in ['out/hllc_n100.json','out/hllc_n200.json','out/hllc_n400.json','out/hllc_n800.json','out/muscl_n400.json','out/ugen_n400.json']:
    d=json.load(open(f)); rc=d['r_bin_centers']; h=d['h_fine']
    print(f"{d['label']:14s} h={h:.4f}")
    for s,(t,r2) in zip(d['snapshots'],R2):
        for floor in (1.0,1.1):
            R,rlo,rhi=mw(rc,s['bin_rho'],floor)
            ex=LAM[floor]*r2
            print(f"   t={t:.2f} fl={floor}  R={R:.5f} ex={ex:.5f} dR={R-ex:+.5f} ({100*(R-ex)/ex:+.3f}%) dR/h={(R-ex)/h:+.2f} win[{rlo:.3f},{rhi:.3f}]")
