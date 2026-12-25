"""Compares CalcMoon in C and on libq (compare.c, on stdin) with the same formulas in 50 decimal digits.

It reads the tables from astronomy.c, and fails unless libq is within 2e-6 arcsec and 2 mm, about what the C code reaches.
"""
import pathlib,re,sys
from decimal import Decimal as D, getcontext
getcontext().prec=50
PI=D('3.14159265358979323846264338327950288419716939937510582097494459'); TP=2*PI
def sincos(x):
    x=x%TP; k=0
    x/=16
    s=t=x; n=1
    while abs(t)>D('1e-48'): t=-t*x*x/((n+1)*(n+2)); n+=2; s+=t
    c=t=D(1); n=0
    while abs(t)>D('1e-48'): t=-t*x*x/((n+1)*(n+2)); n+=2; c+=t
    for _ in range(4): s,c=2*s*c,c*c-s*s
    return s,c
src=(pathlib.Path(__file__).parent.parent/'astronomy.c').read_text(); i=src.index('static void CalcMoon('); b=src[i:src.index('SolarN(ctx);\n    Planetary',i)]
rows=[(tuple(map(D,r[:4])),tuple(map(int,r[4:]))) for r in re.findall(r'AddSol\(ctx,\s*(\S+?),\s*(\S+?),\s*(\S+?),\s*(\S+?),\s*(-?\d+),\s*(-?\d+),\s*(-?\d+),\s*(-?\d+)\);',b)]
nb=src[src.index('static void SolarN'):src.index('static void Planetary')]
nod=[(D(a),tuple(map(int,q))) for a,*q in re.findall(r'ADDN\(\s*([-+.\d]+),\s*([-+]?\d+),\s*([-+]?\d+),\s*([-+]?\d+),\s*([-+]?\d+)\)',nb)]
pb=src[src.index('static void Planetary'):src.index('int _CalcMoonCount')]
pla=[(D(a),D(p),D(q.replace(' ',''))) for a,p,q in re.findall(r'([-+]\d+\.\d+)\*Sine\((\d+\.\d+)\s*([-+]\s*\d+\.\d+)\*T\)',pb)]
assert (len(rows),len(nod),len(pla))==(104,10,11)
def moon(T):
    S=lambda p,q:sincos(TP*((D(p)+D(q)*T)%1))[0]
    S1,S2,S3,S4,S5,S6,S7=S('0.19833','0.05611'),S('0.27869','0.04508'),S('0.16827','-0.36903'),S('0.34734','-5.37261'),S('0.10498','-5.37899'),S('0.42681','-0.41855'),S('0.14943','-5.37511')
    d=D; DL0=d('.84')*S1+d('.31')*S2+d('14.27')*S3+d('7.26')*S4+d('.28')*S5+d('.24')*S6; DL=d('2.94')*S1+d('.31')*S2+d('14.27')*S3+d('9.34')*S4+d('1.12')*S5+d('.83')*S6; DLS=-d('6.40')*S1-d('1.89')*S6; DF=d('.21')*S1+d('.31')*S2+d('14.27')*S3-d('88.70')*S4-d('15.30')*S5+d('.24')*S6-d('1.86')*S7; DD=DL0-DLS
    G=-d('3332e-9')*S('0.59734','-5.37261')-d('539e-9')*S('0.35498','-5.37899')-d('64e-9')*S('0.39943','-5.37511')
    A=648000/PI; P=lambda a,b,c,x:TP*((d(a)+d(b)*T+d(c)*T*T)%1)+x/A
    L0=P('0.60643382','1336.85522467','-0.00000313',DL0); L=P('0.37489701','1325.55240982','0.00002565',DL); LS=P('0.99312619','99.99735956','-0.00000044',DLS); F=P('0.25909118','1342.22782980','-0.00000892',DF); Dd=P('0.82736186','1236.85308708','-0.00000397',DD)
    fac=[d('1.000002208'),d('0.997504612')-d('0.002495388')*T,d('1.000002708')+d('139.978')*G,d(1)]
    def term(m):
        ang=sum(k*a for k,a in zip(m,(L,LS,F,Dd))); amp=d(1)
        for k,f in zip(m,fac): amp*=f**abs(k)
        s,c=sincos(ang); return amp*s,amp*c
    lam=ds=g=d(0); par=d('3422.7')
    for (a,b_,c_,e),m in rows: s,c=term(m); lam+=a*s; ds+=b_*s; g+=c_*c; par+=e*c
    N=sum(a*term(m)[0] for a,m in nod); lam+=sum(a*S(p,q) for a,p,q in pla)
    s=F+ds/A; lat=fac[2]*(d('18519.7')+g)*sincos(s)[0]-d('6.24')*sincos(3*s)[0]+N
    return (L0+lam/A)%TP, lat/A, d('6378.1366')/(d('0.999953253')*par/A)
w=[[D(0)]*3,[D(0)]*3]; n=0; KM=D('149597870.69098932')
for l in sys.stdin:
    v=list(map(float,l.split())); r=moon(D(v[0])); n+=1
    for k in (0,1):
        o=v[1+3*k:4+3*k]; e=abs(D(o[0])-r[0]); e=min(e,abs(e-TP)); w[k][0]=max(w[k][0],e*648000/PI); w[k][1]=max(w[k][1],abs(D(o[1])-r[1])*648000/PI); w[k][2]=max(w[k][2],abs(D(o[2])*KM-r[2]))
for k,m in enumerate(('C','libq')): print(f"{m:4} largest error in {n} times: longitude {float(w[k][0]):.2e} arcsec, latitude {float(w[k][1]):.2e} arcsec, distance {float(w[k][2])*1e6:.2f} mm")
sys.exit(n==0 or w[1][0]>D('2e-6') or w[1][1]>D('2e-6') or w[1][2]>D('2e-6'))
