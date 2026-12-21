#!/usr/bin/env python3
"""Angular checks for the Wigner and rms sections of the manual (manual_reorg.tex).

Needs sympy. Run: python3 angular_checks.py
For random quantum numbers it compares
 1. the angular sum in wigner_iso_ob3::get_me (transcribed from src/wigner_iso_ob3.cpp) with the angular
    integrals of the partial wave expansion (products of four Gaunt integrals),
 2. the 3j formula of the manual (Eq. wigner_master) with the same integrals,
 3. the angular sum in rms_iso_ob::get_me (np branch, src/rms_iso_ob.cpp) with its Gaunt integrals,
 4. the tensor-correlation matrix elements of operator_virtual_iso_ob::get_tensor_me (the S12 matrix in the coupled
    (l, S=1, J) basis times the isospin factor 4T-3) with S12 = 3 (s1.r)(s2.r) - s1.s2 integrated over the angles
    explicitly (spin-1 matrices, spherical harmonics, Clebsch-Gordan coupling; needs numpy).
    The angular sum of the correlated terms (get_me_corr_*) is the sum of check 1 with the orbital quantum numbers
    kA, kB in place of lA, lB (the correlation operators only change l -> k at fixed j and S, see the loops over kB in
    src/wigner_iso_ob3.cpp), so check 1 with the generator below covers it: kB runs over jB-1..jB+1, i.e. the same
    set of (l, j, S) triples that gen_wigner draws.
In each case the ratio must be one constant (printed), anything else is a mismatch.
Expected: 1. 1/(16 pi^2); 2. 1/(16 pi^2) (m arguments and hats as in the corrected manual); 3. 3/(4 pi); 4. difference 0.
"""
import random
from functools import lru_cache
from math import sqrt, pi
from sympy.physics.wigner import wigner_3j, gaunt
import numpy as np
import sympy as sp

@lru_cache(maxsize=None)
def w3(a,b,c,d,e,f):
    return float(wigner_3j(a,b,c,d,e,f))
def cg(j1,m1,j2,m2,J,M):
    if m1+m2!=M: return 0.
    return (-1)**(j1-j2+M)*sqrt(2*J+1)*w3(j1,j2,J,m1,m2,-M)
def h(x): return sqrt(2*x+1)
@lru_cache(maxsize=None)
def Ystar_gaunt(l1,m1,star1,l2,m2,star2,l3,m3,star3):
    """integral of Y_l1m1 Y_l2m2 Y_l3m3 over the sphere, with optional complex conjugation of each"""
    ph=1; mm=[]
    for (l,m,s) in ((l1,m1,star1),(l2,m2,star2),(l3,m3,star3)):
        if s: ph*=(-1)**(m%2); mm.append(-m)
        else: mm.append(m)
    return ph*float(gaunt(l1,l2,l3,mm[0],mm[1],mm[2]))

def code_sum(lA,lB,S,jA,jB,mjA,mjB,LA,LB,MLA,MLB,l,la,k,q):
    kA,kB=lA,lB
    w0=w3(LA,l,q,0,0,0)*w3(LB,la,q,0,0,0)
    if w0==0: return 0.
    s=0.
    for MS in range(-S,S+1):
        mkA=mjA-MS; mkB=mjB-MS
        if MLA+mkA!=MLB+mkB: continue
        c=(-1)**((mjA+mjB+kA+kB)%2)*sqrt((2*jA+1)*(2*jB+1))*w3(kA,S,jA,mkA,MS,-mjA)*w3(kB,S,jB,mkB,MS,-mjB)
        t1=w3(kB,l,k,0,0,0)*w3(kA,la,k,0,0,0)
        if c==0 or t1==0: continue
        sq=sqrt((2*LA+1)*(2*LB+1)*(2*kA+1)*(2*kB+1))*(2*l+1)*(2*la+1)*(2*q+1)*(2*k+1)
        for mq in range(-q,q+1):
            ml=-mq-MLA; mla=-mq-MLB; mk=-ml-mkB
            if abs(ml)>l or abs(mla)>la or abs(mk)>k: continue
            t2=w0*w3(LA,l,q,MLA,-mq-MLA,mq)*w3(LB,la,q,MLB,-mq-MLB,mq)*w3(kB,l,k,mkB,ml,mk)*w3(kA,la,k,-mkA,-mla,-mk)
            s+=t2*t1*c*sq
    return s

def first_principles(lA,lB,S,jA,jB,mjA,mjB,LA,LB,MLA,MLB,B,A,k,C):
    lp,lq=lA,lB
    F=0.
    for MS in range(-S,S+1):
        mlp=mjA-MS; mlq=mjB-MS
        if abs(mlp)>lp or abs(mlq)>lq: continue
        cgs=cg(lp,mlp,S,MS,jA,mjA)*cg(lq,mlq,S,MS,jB,mjB)
        if cgs==0: continue
        for mk in range(-k,k+1):
            for mA in range(-A,A+1):
                G1=Ystar_gaunt(lp,mlp,True,k,mk,False,A,mA,False)
                if G1==0: continue
                for mB in range(-B,B+1):
                    G2=Ystar_gaunt(lq,mlq,False,k,mk,True,B,mB,True)
                    if G2==0: continue
                    for mC in range(-C,C+1):
                        G3=Ystar_gaunt(LA,MLA,True,B,mB,False,C,mC,False)
                        if G3==0: continue
                        G4=Ystar_gaunt(LB,MLB,False,A,mA,True,C,mC,True)
                        F+=cgs*G1*G2*G3*G4
    return F


# ---- partial wave integrals with the bra/ket labels of the manual: B pairs with L, A with L'
def fp(lp,mlp,lq,mlq,L,ML,Lp,MLp,A,B,k,C):
    F=0.
    for mk in range(-k,k+1):
      for mA in range(-A,A+1):
        G1=Ystar_gaunt(lp,mlp,True,k,mk,False,A,mA,False)
        if G1==0: continue
        for mB in range(-B,B+1):
          G2=Ystar_gaunt(lq,mlq,False,k,mk,True,B,mB,True)
          if G2==0: continue
          for mC in range(-C,C+1):
            G3=Ystar_gaunt(L,ML,True,B,mB,False,C,mC,False)
            if G3==0: continue
            G4=Ystar_gaunt(Lp,MLp,False,A,mA,True,C,mC,True)
            F+=G1*G2*G3*G4
    return F

def manual_3j(lp,mlp,lq,mlq,L,ML,Lp,MLp,A,B,k,C):
    s=0.
    for mk in range(-k,k+1):
      for mA in range(-A,A+1):
        for mB in range(-B,B+1):
          for mC in range(-C,C+1):
            s+=(w3(k,A,lp,mk,mA,-mlp)*w3(lp,A,k,0,0,0)*w3(lq,B,k,mlq,-mB,-mk)*w3(lq,B,k,0,0,0)
                *w3(L,B,C,-ML,mB,mC)*w3(L,B,C,0,0,0)*w3(Lp,A,C,-MLp,mA,mC)*w3(Lp,A,C,0,0,0))
    return s*h(lp)*h(lq)*h(L)*h(Lp)*(h(A)*h(B)*h(C))**2*(2*k+1)

# ---- rms
def code_angular(lA,lB,S,jA,jB,mjA,mjB,LA,LB,MLA,MLB):
    kA,kB=lA,lB
    t1=w3(LB,1,LA,0,0,0)*w3(kB,1,kA,0,0,0)
    if t1==0: return 0.
    ang=0.
    for MS in range(-S,S+1):
        mkA=mjA-MS; mkB=mjB-MS
        if MLA+mkA!=MLB+mkB: continue
        cgv=w3(kA,S,jA,mkA,MS,-mjA)*w3(kB,S,jB,mkB,MS,-mjB)
        if cgv==0: continue
        im=0.
        for mq in (-1,0,1):
            im+=w3(LB,1,LA,MLB,mq,-MLA)*w3(kB,1,kA,mkB,-mq,-mkA)*(-1)**(mq%2)
        ang+=im*(-1)**((MLA+mkA)%2)*cgv
    return ang*sqrt((2*jA+1)*(2*jB+1)*(2*LA+1)*(2*LB+1)*(2*kA+1)*(2*kB+1))*(-1)**((mjA+mjB+kA+kB)%2)*t1
def fp_rms(lA,lB,S,jA,jB,mjA,mjB,LA,LB,MLA,MLB):
    lp,lq=lA,lB; F=0.
    for MS in range(-S,S+1):
        mlp=mjA-MS; mlq=mjB-MS
        if abs(mlp)>lp or abs(mlq)>lq: continue
        c=cg(lp,mlp,S,MS,jA,mjA)*cg(lq,mlq,S,MS,jB,mjB)
        if c==0: continue
        for m in (-1,0,1):
            G1=Ystar_gaunt(LA,MLA,True,1,m,False,LB,MLB,False)
            G2=Ystar_gaunt(lp,mlp,True,1,-m,False,lq,mlq,False)
            F+=c*(-1)**(m%2)*G1*G2
    return F


# ---- 4. tensor correlation: S12 in the coupled basis vs the explicit angular integral
def _ylm_table(lmax, theta, phi):
    th, ph = sp.symbols('th ph')
    tab = {}
    for l in range(lmax+1):
        for m in range(-l, l+1):
            f = sp.lambdify((th, ph), sp.Ynm(l, m, th, ph).expand(func=True), 'numpy')
            tab[(l, m)] = f(theta, phi)
    return tab

def tensor_matrix_elements(J, lmax=6):
    """{(la, l): <(la 1) J M| S12 |(l 1) J M>} from the explicit operator, for all allowed l, la, M-independence checked."""
    xg, wg = np.polynomial.legendre.leggauss(24)
    nph = 40
    phis = 2*np.pi*(np.arange(nph)+0.5)/nph
    cth, ph = np.meshgrid(xg, phis, indexing='ij')
    th = np.arccos(cth)
    w = np.outer(wg, np.full(nph, 2*np.pi/nph))
    Y = _ylm_table(lmax, th, ph)
    sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])/np.sqrt(2)          # spin 1, basis m = +1, 0, -1
    sy = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]])/np.sqrt(2)
    sz = np.diag([1., 0., -1.])
    rx, ry, rz = np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), cth
    out = {}
    def state(l, M):
        """|(l 1) J M> as {(m_l, ms_index): coefficient}"""
        c = {}
        for ms in (1, 0, -1):
            ml = M-ms
            if abs(ml) <= l:
                c[(ml, 1-ms)] = cg(l, ml, 1, ms, J, M)
        return c
    for l in range(max(J-1, 0), J+2):
        for la in range(max(J-1, 0), J+2):
            vals = []
            for M in range(-J, J+1):
                bra, ket = state(la, M), state(l, M)
                tot = 0.
                for (mla, ia), ca in bra.items():
                    for (ml, ib), cb in ket.items():
                        # <ia| (S.r)^2 |ib> at every angle: (S.r)^2 = sum_ij S_i S_j r_i r_j
                        sr = None
                        smat = [sx, sy, sz]; rr = [rx, ry, rz]
                        elem = 0
                        for i in range(3):
                            for j in range(3):
                                elem = elem + (smat[i] @ smat[j])[ia, ib]*rr[i]*rr[j]
                        s12 = 6*elem - 4*(1.0 if ia == ib else 0.)
                        tot += ca*cb*np.sum(w*np.conj(Y[(la, mla)])*Y[(l, ml)]*s12)
                vals.append(tot)
            vals = np.array(vals)
            assert np.allclose(vals, vals[0], atol=1e-9), "M dependence for J=%d l=%d la=%d" % (J, l, la)
            out[(la, l)] = vals[0]
    return out

def code_tensor_me(la, l, S, J, T):
    """operator_virtual_iso_ob::get_tensor_me transcribed (returns None where the code returns 0 / false)."""
    if S != 1: return None
    fT = 4*T-3
    if l == J-1:
        if la == J-1: s = -2.*(J-1)/(2*J+1.)*fT
        elif la == J+1: s = 6.*sqrt(J*(J+1))/(2*J+1.)*fT
        else: return None
    elif l == J:
        if la == J: s = 2*fT
        else: return None
    elif l == J+1:
        if la == J-1: s = 6.*sqrt(J*(J+1))/(2*J+1.)*fT
        elif la == J+1: s = -2.*(J+2)/(2*J+1.)*fT
        else: return None
    else: return None
    return s

def check_tensor():
    worst = 0.; n = 0
    for J in range(0, 5):
        me = tensor_matrix_elements(J)
        for (la, l), v in me.items():
            for T in (0, 1):
                c = code_tensor_me(la, l, 1, J, T)
                # explicit value: S12 (x) tau1.tau2, tau1.tau2 = 4T-3; parity: l and la must have the same parity, S=1 needs l+S+T odd
                if (l-la) % 2 != 0 or l < 0 or la < 0: continue
                if abs(l-1) > J or abs(la-1) > J: continue  # (l, S=1, J) violates the triangle rule: no such state (e.g. J=0, l=0)
                if c is None:
                    # the code claims zero: the explicit element must vanish
                    assert abs(v) < 1e-9, "code returns 0 but S12 element is %g (J=%d l=%d la=%d)" % (v, J, l, la)
                else:
                    worst = max(worst, abs(c-v*(4*T-3))); n += 1
    print("4. tensor matrix elements: %d code values checked, max |code - explicit| = %.2e" % (n, worst))
    assert worst < 1e-9

def run(name, gen, f1, f2, n=12, seed=1):
    random.seed(seed); rs=set(); k=0
    while k<n:
        q=gen(); a=f1(*q); b=f2(*q)
        if abs(a)<1e-12 and abs(b)<1e-12: continue
        k+=1; rs.add(None if abs(a)<1e-12 else round(b/a,5))
    print(name, "ratios:", rs)

def gen_wigner():
    lA=random.randint(0,2); lB=random.randint(0,2); S=random.randint(0,1)
    jA=random.randint(abs(lA-S),lA+S); jB=random.randint(abs(lB-S),lB+S)
    LA=random.randint(0,3); LB=random.randint(0,3); q=random.randint(0,3)
    return (lA,lB,S,jA,jB,random.randint(-jA,jA),random.randint(-jB,jB),LA,LB,random.randint(-LA,LA),random.randint(-LB,LB),
            random.randint(abs(LA-q),LA+q),random.randint(abs(LB-q),LB+q),random.randint(0,4),q)
def gen_free():
    lp=random.randint(0,2); lq=random.randint(0,2); L=random.randint(0,3); Lp=random.randint(0,3)
    return (lp,random.randint(-lp,lp),lq,random.randint(-lq,lq),L,random.randint(-L,L),Lp,random.randint(-Lp,Lp),
            random.randint(0,4),random.randint(0,4),random.randint(0,4),random.randint(0,4))
def gen_rms():
    lA=random.randint(0,3); lB=random.randint(0,3); S=random.randint(0,1)
    jA=random.randint(abs(lA-S),lA+S); jB=random.randint(abs(lB-S),lB+S)
    LA=random.randint(0,3); LB=random.randint(0,3)
    return (lA,lB,S,jA,jB,random.randint(-jA,jA),random.randint(-jB,jB),LA,LB,random.randint(-LA,LA),random.randint(-LB,LB))

if __name__=="__main__":
    print("expected 1/(16 pi^2) =", round(1/(16*pi**2),5), " 3/(4 pi) =", round(3/(4*pi),5))
    run("1. get_me vs integrals", gen_wigner, code_sum, lambda *a: first_principles(*a))
    run("2. manual 3j vs integrals", gen_free, lambda *a: manual_3j(*a), lambda *a: fp(*a))
    run("3. rms angular vs integrals", gen_rms, code_angular, fp_rms)
    check_tensor()
