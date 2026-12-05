import sys, math, json
sys.path.insert(0, '..')
sys.path.insert(0, '.')
import importlib.util
spec = importlib.util.spec_from_file_location("sx", "sedov_exact.py")
sx = importlib.util.module_from_spec(spec); spec.loader.exec_module(sx)
sol = sx.Sedov()
rho2 = sol.gpogm * sx.RHO0
print("rho2", rho2, "alpha", sol.alpha)
# lambda_c where rho = rho0  <=> g = 1/rho2
lo, hi = 1e-8, 1.0
for _ in range(300):
    mid = 0.5*(lo+hi)
    if sol.at_lambda(mid)[1] < 1.0/rho2: lo = mid
    else: hi = mid
lam_c = 0.5*(lo+hi)
print("lam_c (rho=rho0 crossing) =", repr(lam_c))

def excess(lam):
    return rho2*sol.at_lambda(lam)[1] - 1.0

# Gauss-Legendre on [lam_c, 1]
num = sx._integrate(lambda l: excess(l)*l*l, lam_c, 1.0, panels=400)
den = sx._integrate(lambda l: excess(l)*l,   lam_c, 1.0, panels=400)
lam_mw = num/den
print("lam_mw =", repr(lam_mw))
# mass of the shell per unit  (2 pi rho0 r2^2): integral excess*lam dlam
print("shell excess integral (den) =", den, " -> excess mass = 2pi r2^2 * den")
# deficit check: integral over [0,lam_c] of (1 - rho2 g) lam dlam should equal den
dfc = sx._integrate(lambda l: (1.0 - rho2*sol.at_lambda(l)[1])*l, 1e-9, lam_c, panels=400)
print("cavity deficit integral =", dfc, " ratio def/exc =", dfc/den)
# also momentum-weighted: weight rho*u_r
def mom(lam):
    f,g,h = sol.at_lambda(lam)
    return rho2*g*f   # proportional to rho*u
numm = sx._integrate(lambda l: mom(l)*l*l, 1e-9, 1.0, panels=400)
denm = sx._integrate(lambda l: mom(l)*l,   1e-9, 1.0, panels=400)
print("lam_mom (momentum weighted, whole disc) =", repr(numm/denm))
