#!/usr/bin/env python3
import math
import mpmath as mp
mp.mp.dps = 90
mp.iv.dps = 45
iv = mp.iv

def _ends(I):
    """Return the binary endpoints of an iv.mpf exactly as mp.mpf values."""
    a, b = I._mpi_
    return mp.make_mpf(a), mp.make_mpf(b)

def lo(I): return mp.make_mpf(I._mpi_[0])
def hi(I): return mp.make_mpf(I._mpi_[1])
def mid(I): return 0.5*(lo(I)+hi(I))
def wid(I): return hi(I)-lo(I)

def contains0(I): return lo(I) <= 0.0 <= hi(I)

def abs_upper(z):
    if hasattr(z,'real'):
        xa,xb=_ends(z.real); ya,yb=_ends(z.imag)
        ux=max(abs(xa),abs(xb)); uy=max(abs(ya),abs(yb))
        return hi(iv.sqrt(iv.mpf([ux,ux])**2+iv.mpf([uy,uy])**2))
    a,b=_ends(z); return max(abs(a),abs(b))

def abs_lower(z):
    xa,xb=_ends(z.real); ya,yb=_ends(z.imag)
    dx = mp.mpf(0) if xa <= 0 <= xb else min(abs(xa),abs(xb))
    dy = mp.mpf(0) if ya <= 0 <= yb else min(abs(ya),abs(yb))
    return lo(iv.sqrt(iv.mpf([dx,dx])**2+iv.mpf([dy,dy])**2))

def rect_contains(outer, inner, strict=False):
    eps=0.0
    if strict:
        return (lo(outer.real)<lo(inner.real) and hi(inner.real)<hi(outer.real)
                and lo(outer.imag)<lo(inner.imag) and hi(inner.imag)<hi(outer.imag))
    return (lo(outer.real)<=lo(inner.real) and hi(inner.real)<=hi(outer.real)
            and lo(outer.imag)<=lo(inner.imag) and hi(inner.imag)<=hi(outer.imag))

def cconst(theta):
    theta = theta if hasattr(theta, '_mpi_') else iv.mpf(theta)
    return iv.cos(theta) + 1j*iv.sin(theta)

def symrect(rad):
    R=iv.mpf(rad); r=max(abs(lo(R)),abs(hi(R)))
    return iv.mpc([-r,r],[-r,r])

def phi_log1p(q,N=28):
    # log(1+q)/q = sum (-1)^n q^n/(n+1), rigorous disk tail
    s=iv.mpc(0); term=iv.mpc(1)
    for n in range(N):
        s += ((-1)**n)*term/(n+1)
        term *= q
    qm=abs_upper(q)
    if qm >= 1: raise ValueError('phi q >=1')
    Q=iv.mpf([qm,qm])
    tail = hi(Q**N/((N+1)*(1-Q)))
    return s + symrect(tail)

def psi_expm1(y,N=20):
    # (exp(y)-1)/y = sum y^n/(n+1)!, rigorous disk tail
    s=iv.mpc(0); term=iv.mpc(1); fact=1
    # coefficient 1/(n+1)!
    for n in range(N):
        if n>0: term *= y
        fact *= (n+1)
        s += term/fact
    ym=abs_upper(y)
    # tail <= e^ym ym^N/(N+1)! ; term indexing starts n=N
    factN=math.factorial(N+1)
    Y=iv.mpf([ym,ym])
    tail=hi(iv.exp(Y)*(Y**N)/factN)
    return s+symrect(tail)

def root_branch_box(k,m,A,iters=5):
    ang=iv.pi*(2*m+1)/k
    zeta=cconst(ang); b=zeta**(-2)
    # global invariant square around -b; J>100 implies a<19/119<0.16
    R0=-b+symrect('0.35')
    e0=iv.exp(-2*A*R0/k); q0=A*b*e0
    qm=abs_upper(q0)
    Q=iv.mpf([qm,qm]); lip=hi((iv.mpf(2)/k)*Q/(1-Q))
    T0=-b*e0*phi_log1p(q0)
    if not rect_contains(R0,T0):
        R0=-b+symrect('0.55')
        e0=iv.exp(-2*A*R0/k); q0=A*b*e0
        qm=abs_upper(q0); Q=iv.mpf([qm,qm]); lip=hi((iv.mpf(2)/k)*Q/(1-Q))
        T0=-b*e0*phi_log1p(q0)
        if not rect_contains(R0,T0):
            raise ValueError(('no invariant root box',k,m,A,T0))
    if lip >= 0.12:
        raise ValueError(('weak contraction',k,m,lip))
    R=T0
    for _ in range(iters):
        e=iv.exp(-2*A*R/k); q=A*b*e
        R=-b*e*phi_log1p(q)
    return zeta,b,R,lip

def root_rx(k,b,A,R):
    w=A*R
    e=iv.exp(-2*w/k)
    q=A*b*e
    t=b*e/(1+q)
    wa=-t/(1-(2*A/k)*t)
    return wa-R

class Dual:
    __slots__=('v','d')
    def __init__(self,v,d=0): self.v=v; self.d=d
    def __add__(self,o):
        o=o if isinstance(o,Dual) else Dual(o,0); return Dual(self.v+o.v,self.d+o.d)
    __radd__=__add__
    def __neg__(self): return Dual(-self.v,-self.d)
    def __sub__(self,o): return self+(- (o if isinstance(o,Dual) else Dual(o,0)))
    def __rsub__(self,o): return (o if isinstance(o,Dual) else Dual(o,0))-self
    def __mul__(self,o):
        o=o if isinstance(o,Dual) else Dual(o,0); return Dual(self.v*o.v,self.d*o.v+self.v*o.d)
    __rmul__=__mul__
    def inv(self): return Dual(1/self.v,-self.d/(self.v*self.v))
    def __truediv__(self,o): return self*(o if isinstance(o,Dual) else Dual(o,0)).inv()
    def __rtruediv__(self,o): return (o if isinstance(o,Dual) else Dual(o,0))/self

def dexp(x):
    e=iv.exp(x.v); return Dual(e,e*x.d)

def dpsi_expm1(y,N=20):
    # AD evaluate series; tail derivative overkill handled by natural exp quotient derivative via series one extra
    s=Dual(iv.mpc(0),iv.mpc(0)); term=Dual(iv.mpc(1),iv.mpc(0)); fact=1
    for n in range(N):
        if n>0: term=term*y
        fact *= (n+1)
        s=s+term/fact
    ym=abs_upper(y.v)
    Y=iv.mpf([ym,ym])
    tail=hi(iv.exp(Y)*(Y**N)/math.factorial(N+1))
    # derivative tail bound: sum_{n>=N} n |y|^(n-1)/(n+1)! * |y'| <= e^ym*ym^(N-1)/(N!)*|y'|
    dym=abs_upper(y.d)
    if ym>0:
        DY=iv.mpf([dym,dym])
        dtail=hi(iv.exp(Y)*(Y**max(0,N-1))*DY/math.factorial(N))
    else:
        dtail=mp.mpf(0)
    return Dual(s.v+symrect(tail),s.d+symrect(dtail))

def branch_C_dual(k,m,zeta,A,R,Rx):
    # derivative wrt x=log a
    AD=Dual(A,A); RD=Dual(R,Rx); w=AD*RD
    z=-zeta**(-2)
    if m==(k-1)//2:  # negative real root, z=-1, cancel factor a
        two_over_k=iv.mpf(2)/k
        one_minus_two_over_k=iv.mpf(1)-two_over_k
        y=w*two_over_k
        eq=RD*two_over_k*dpsi_expm1(y)  # (e^(2w/k)-1)/a
        den2=Dual(k,0)-2*AD*dexp(w*one_minus_two_over_k)
        C= -dexp(w)/(eq*den2)
        return C
    num=AD*z*dexp(w)
    two_over_k=iv.mpf(2)/k
    den1=dexp(w*two_over_k)+z
    den2=Dual(k,0)+2*AD*z*dexp(w*(iv.mpf(1)-two_over_k))
    return num/(den1*den2)

def sheet_HD_jac_box(k,c,p,xlo,xhi,tlo,thi, cache=None):
    X=iv.mpf([xlo,xhi]); A=iv.exp(X); T=iv.mpf([tlo,thi])
    s=1/(2+A); sx=-(A)/(2+A)**2
    vals=[s,s]; dx=[sx,sx]; dt=[iv.mpf(0),iv.mpf(0)]
    sg=-1 if p else 1
    rootdata=[]
    for m in range(k):
        zeta,b,R,lip=root_branch_box(k,m,A)
        Rx=root_rx(k,b,A,R)
        CD=branch_C_dual(k,m,zeta,A,R,Rx)
        rootdata.append((zeta,R,Rx,CD,lip))
        for ii,h in enumerate((2,k)):
            E=2*c+2-h
            Ek=iv.mpf(E)/k
            B=R*((1-A)*T + A*Ek)
            ph=iv.exp(B)
            const=sg*(zeta**E)
            term=CD.v*const*ph
            vals[ii]+=term.real
            # x derivative exponent: Rx*((1-A)T + A E/k) + R*A*(-T+E/k)
            Bx=Rx*((1-A)*T + A*Ek) + R*A*(-T+Ek)
            tx=(CD.d*const*ph + CD.v*const*ph*Bx).real
            tt=(CD.v*const*ph*(R*(1-A))).real
            dx[ii]+=tx; dt[ii]+=tt
    # H=F+G, D=F-G
    H=vals[0]+vals[1]; D=vals[0]-vals[1]
    Hx=dx[0]+dx[1]; Ht=dt[0]+dt[1]
    Dx=dx[0]-dx[1]; Dt=dt[0]-dt[1]
    return (H,D), ((Hx,Ht),(Dx,Dt)), rootdata

def point_HD(k,c,p,x,t):
    vals,jac,_=sheet_HD_jac_box(k,c,p,x,x,t,t)
    return vals,jac

def centered_HD(k,c,p,xlo,xhi,tlo,thi):
    xc=0.5*(xlo+xhi); tc=0.5*(tlo+thi)
    assert xlo <= xc <= xhi and tlo <= tc <= thi
    v0,_=point_HD(k,c,p,xc,tc)
    _,J,_=sheet_HD_jac_box(k,c,p,xlo,xhi,tlo,thi)
    DX=iv.mpf([xlo,xhi])-iv.mpf([xc,xc])
    DT=iv.mpf([tlo,thi])-iv.mpf([tc,tc])
    out=[]
    for i in range(2): out.append(v0[i]+J[i][0]*DX+J[i][1]*DT)
    return tuple(out),J

def FG_from_HD(vals):
    H,D=vals; return ((H+D)/2,(H-D)/2)

def FG_jac_from_HD(J):
    Hx,Ht=J[0];Dx,Dt=J[1]
    return (((Hx+Dx)/2,(Ht+Dt)/2),((Hx-Dx)/2,(Ht-Dt)/2))

class XCache:
    __slots__=('k','xlo','xhi','A','s','sx','roots')
    def __init__(self,k,xlo,xhi):
        self.k=k;self.xlo=xlo;self.xhi=xhi
        X=iv.mpf([xlo,xhi]);A=iv.exp(X);self.A=A
        self.s=1/(2+A);self.sx=-A/(2+A)**2
        rr=[]
        for m in range(k):
            zeta,b,R,lip=root_branch_box(k,m,A)
            Rx=root_rx(k,b,A,R)
            CD=branch_C_dual(k,m,zeta,A,R,Rx)
            rr.append((zeta,R,Rx,CD,lip))
        self.roots=rr

def sheet_HD_from_cache(cache,c,p,tlo,thi):
    k=cache.k;A=cache.A;T=iv.mpf([tlo,thi])
    vals=[cache.s,cache.s]; dx=[cache.sx,cache.sx];dt=[iv.mpf(0),iv.mpf(0)]
    sg=-1 if p else 1
    for zeta,R,Rx,CD,lip in cache.roots:
        for ii,h in enumerate((2,k)):
            E=2*c+2-h
            Ek=iv.mpf(E)/k
            Q=(1-A)*T+A*Ek
            B=R*Q;ph=iv.exp(B);const=sg*(zeta**E)
            term=CD.v*const*ph;vals[ii]+=term.real
            Bx=Rx*Q+R*A*(-T+Ek)
            dx[ii]+=(CD.d*const*ph+CD.v*const*ph*Bx).real
            dt[ii]+=(CD.v*const*ph*(R*(1-A))).real
    return (vals[0]+vals[1],vals[0]-vals[1]), ((dx[0]+dx[1],dt[0]+dt[1]),(dx[0]-dx[1],dt[0]-dt[1]))

def centered_HD_cached(k,c,p,xlo,xhi,tlo,thi,boxcache=None,pointcache=None):
    xc=0.5*(xlo+xhi);tc=0.5*(tlo+thi)
    assert xlo <= xc <= xhi and tlo <= tc <= thi
    key=(k,xlo,xhi)
    if boxcache is None: boxcache={}
    if key not in boxcache: boxcache[key]=XCache(k,xlo,xhi)
    bcache=boxcache[key]
    pkey=(k,xc)
    if pointcache is None: pointcache={}
    if pkey not in pointcache: pointcache[pkey]=XCache(k,xc,xc)
    pcache=pointcache[pkey]
    v0,_=sheet_HD_from_cache(pcache,c,p,tc,tc)
    _,J=sheet_HD_from_cache(bcache,c,p,tlo,thi)
    DX=iv.mpf([xlo,xhi])-iv.mpf([xc,xc]);DT=iv.mpf([tlo,thi])-iv.mpf([tc,tc])
    out=(v0[0]+J[0][0]*DX+J[0][1]*DT, v0[1]+J[1][0]*DX+J[1][1]*DT)
    return out,J

def base_UV_from_cache(cache,c,tlo,thi):
    # spectral parts U=S2+Sk, V=S2-Sk and x/theta derivatives; no parity sign
    k=cache.k;A=cache.A;T=iv.mpf([tlo,thi])
    S=[iv.mpf(0),iv.mpf(0)]; dx=[iv.mpf(0),iv.mpf(0)];dt=[iv.mpf(0),iv.mpf(0)]
    for zeta,R,Rx,CD,lip in cache.roots:
        for ii,h in enumerate((2,k)):
            E=2*c+2-h;Ek=iv.mpf(E)/k;Q=(1-A)*T+A*Ek;B=R*Q;ph=iv.exp(B);const=zeta**E
            term=CD.v*const*ph;S[ii]+=term.real
            Bx=Rx*Q+R*A*(-T+Ek)
            dx[ii]+=(CD.d*const*ph+CD.v*const*ph*Bx).real
            dt[ii]+=(CD.v*const*ph*(R*(1-A))).real
    return (S[0]+S[1],S[0]-S[1]), ((dx[0]+dx[1],dt[0]+dt[1]),(dx[0]-dx[1],dt[0]-dt[1]))

def centered_both_parities_cached(k,c,xlo,xhi,tlo,thi,boxcache=None,pointcache=None):
    xc=0.5*(xlo+xhi);tc=0.5*(tlo+thi)
    assert xlo <= xc <= xhi and tlo <= tc <= thi
    if boxcache is None: boxcache={}
    if pointcache is None: pointcache={}
    key=(k,xlo,xhi)
    if key not in boxcache: boxcache[key]=XCache(k,xlo,xhi)
    pkey=(k,xc)
    if pkey not in pointcache: pointcache[pkey]=XCache(k,xc,xc)
    bc=boxcache[key];pc=pointcache[pkey]
    uv0,_=base_UV_from_cache(pc,c,tc,tc)
    _,Juv=base_UV_from_cache(bc,c,tlo,thi)
    DX=iv.mpf([xlo,xhi])-iv.mpf([xc,xc]);DT=iv.mpf([tlo,thi])-iv.mpf([tc,tc])
    out={}
    for p in (0,1):
        sg=-1 if p else 1
        H0=2*pc.s+sg*uv0[0];D0=sg*uv0[1]
        Hx=2*bc.sx+sg*Juv[0][0];Ht=sg*Juv[0][1]
        Dx=sg*Juv[1][0];Dt=sg*Juv[1][1]
        H=H0+Hx*DX+Ht*DT;D=D0+Dx*DX+Dt*DT
        out[p]=((H,D),((Hx,Ht),(Dx,Dt)))
    return out

def centered_both_parities_details(k,c,xlo,xhi,tlo,thi,boxcache=None,pointcache=None):
    xc=0.5*(xlo+xhi);tc=0.5*(tlo+thi)
    assert xlo <= xc <= xhi and tlo <= tc <= thi
    if boxcache is None: boxcache={}
    if pointcache is None: pointcache={}
    key=(k,xlo,xhi)
    if key not in boxcache: boxcache[key]=XCache(k,xlo,xhi)
    pkey=(k,xc)
    if pkey not in pointcache: pointcache[pkey]=XCache(k,xc,xc)
    bc=boxcache[key];pc=pointcache[pkey]
    uv0,_=base_UV_from_cache(pc,c,tc,tc)
    _,Juv=base_UV_from_cache(bc,c,tlo,thi)
    DX=iv.mpf([xlo,xhi])-iv.mpf([xc,xc]);DT=iv.mpf([tlo,thi])-iv.mpf([tc,tc])
    out={}
    for p in (0,1):
        sg=-1 if p else 1
        H0=2*pc.s+sg*uv0[0];D0=sg*uv0[1]
        Hx=2*bc.sx+sg*Juv[0][0];Ht=sg*Juv[0][1]
        Dx=sg*Juv[1][0];Dt=sg*Juv[1][1]
        J=((Hx,Ht),(Dx,Dt))
        H=H0+Hx*DX+Ht*DT;D=D0+Dx*DX+Dt*DT
        out[p]=((H,D),J,(H0,D0))
    return out
