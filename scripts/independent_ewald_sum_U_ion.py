import math,itertools
B=0.529177210903; H=27.211386245988
def coords(f,k): 
    t=open(f).read(); s=t[t.index("&"+k):]; return [float(x)/B for x in s.split("\n")[1].split()[1:4]]
f="benchmark/inputs/U_ion/pme/run.inp"; c=coords(f,"CORE_COORD"); s=coords(f,"SHELL_COORD")
q=(-2.84,6.84); L=30/B; k=171.556/H*B*B; d=[a-b for a,b in zip(c,s)]; r=math.sqrt(sum(x*x for x in d)); V=L**3
for al in (0.35*B,0.5*B):
    e=-al/math.sqrt(math.pi)*(q[0]**2+q[1]**2)-math.pi*(sum(q))**2/(2*V*al*al)
    e-=q[0]*q[1]*math.erf(al*r)/r   # no interaction within the pair
    for n in itertools.product((-1,0,1),repeat=3):
        if n==(0,0,0): continue
        R=L*math.sqrt(sum(x*x for x in n)); e+=.5*(q[0]**2+q[1]**2)*math.erfc(al*R)/R
        R=math.sqrt(sum((x*L+y)**2 for x,y in zip(n,d))); e+=q[0]*q[1]*math.erfc(al*R)/R
    N=22
    for n in itertools.product(range(-N,N+1),repeat=3):
        g=[2*math.pi*x/L for x in n]; g2=sum(x*x for x in g)
        if g2==0: continue
        w=math.exp(-g2/(4*al*al))
        if w<1e-16: continue
        e+=2*math.pi/V/g2*w*(q[0]**2+q[1]**2+2*q[0]*q[1]*math.cos(sum(a*b for a,b in zip(g,d))))
    print("electrostatic",e,"spring",.5*k*r*r,"total",e+.5*k*r*r, "d (Angstrom)",r*B)
