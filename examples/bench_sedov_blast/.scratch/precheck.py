import json, math, glob, os
LAM_MW = 0.9562244484738928
LAM_C  = 0.829220199065793
R2 = {0.25:0.3749969380412562,0.50:0.5303257556263278,0.75:0.649513749370214,1.00:0.7499938760825124}
def mw(rc, rho, rho0=1.0):
    # contiguous excess band around the max
    n=len(rho)
    vals=[(v if v==v else -1e9) for v in rho]
    imax=max(range(n), key=lambda i: vals[i])
    lo=imax
    while lo-1>=0 and vals[lo-1]>rho0: lo-=1
    hi=imax
    while hi+1<n and vals[hi+1]>rho0: hi+=1
    num=den=0.0
    for i in range(lo,hi+1):
        w=(vals[i]-rho0)*rc[i]
        if w<=0: continue
        num+=w*rc[i]; den+=w
    return (num/den if den>0 else float('nan')), rc[lo], rc[hi]
for f in sorted(glob.glob('out/*.json')):
    d=json.load(open(f))
    rc=d['r_bin_centers']
    print(f"{d['label']:16s} h={d['h_fine']:.4f}")
    for s in d['snapshots']:
        t=round(s['time'],2)
        r2=R2[min(R2, key=lambda k: abs(k-t))]
        R,rlo,rhi=mw(rc,s['bin_rho'])
        ex=LAM_MW*r2
        print(f"   t={t:.2f}  R_mw={R:.5f}  exact={ex:.5f}  dR={R-ex:+.5f} ({100*(R-ex)/ex:+.3f}%)  dR/h={(R-ex)/d['h_fine']:+.2f}  band[{rlo:.3f},{rhi:.3f}] exact_band[{LAM_C*r2:.3f},{r2:.3f}]")
