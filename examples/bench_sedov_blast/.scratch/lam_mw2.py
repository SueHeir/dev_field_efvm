import importlib.util, math
spec = importlib.util.spec_from_file_location("sx", "sedov_exact.py")
sx = importlib.util.module_from_spec(spec); spec.loader.exec_module(sx)
sol = sx.Sedov(); rho2 = sol.gpogm * sx.RHO0
def lam_at_rho(rho):
    lo,hi=1e-8,1.0
    for _ in range(300):
        mid=0.5*(lo+hi)
        if sol.at_lambda(mid)[1] < rho/rho2: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
for floor in (1.0,1.05,1.1,1.2,1.5,2.0):
    lf=lam_at_rho(floor)
    ex=lambda l: rho2*sol.at_lambda(l)[1]-1.0
    num=sx._integrate(lambda l: ex(l)*l*l, lf,1.0,panels=400)
    den=sx._integrate(lambda l: ex(l)*l,   lf,1.0,panels=400)
    print(f"floor={floor:4.2f}  lam_f={lf:.9f}  lam_mw={num/den:.9f}  shellmass_frac={den/0.2576478972421379:.4f}")
# momentum weighted over whole disc
mom=lambda l:(lambda fgh:(rho2*fgh[1])*fgh[0])(sol.at_lambda(l))
nm=sx._integrate(lambda l: mom(l)*l*l,1e-9,1.0,panels=400)
dm=sx._integrate(lambda l: mom(l)*l,1e-9,1.0,panels=400)
print("lam_mom(whole disc) =", f"{nm/dm:.9f}")
