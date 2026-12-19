import math, platform, struct
PI4 = 0x3FE921FB54442D18
def bits(x): return struct.unpack('<Q', struct.pack('<d', x))[0]
print("# machine", platform.machine(), platform.system())
n=200; half=1.2; h=2*half/n
rows=[]
for i in range(n//2, n):
    v = -half + (i+0.5)*h
    th = math.atan2(v, v)
    q = th/math.tau*64
    sh = int((v*math.sqrt(2))/h)
    rows.append((i, bits(th)-PI4, int(q), sh))
print("# i  ulp(atan2-pi/4)  sector  shell")
for r in rows:
    if r[1]!=0 or r[2]!=8:
        print("%4d %+3d %2d %3d" % r)
print("# n_offenders", sum(1 for r in rows if r[1]!=0))
