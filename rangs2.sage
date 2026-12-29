# Rangs des 110 jacobiennes (alpha1 = 2, cas 1, E <= 40), effort accru.
# Usage : sage rangs2.sage PART NPART  (courbes d'indice = PART mod NPART)
from cysignals.alarm import alarm, cancel_alarm
import sys, time
from math import gcd
def out(*a):
    print(*a, flush=True)

t0 = time.time()
pari.default("realprecision", 300)
R.<m,n,p,w> = QQ[]
X.<x> = QQ[]
def hess(Q):
    V = R.gens()
    return matrix(QQ, 4, 4, lambda i, j:
        QQ(Q.derivative(V[i]).derivative(V[j])))
def ell(F):
    a, b, c, d, e = F[4], F[3], F[2], F[1], F[0]
    I = 12*a*e - 3*b*d + c^2
    J = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*e*b^2 - 2*c^3
    return EllipticCurve([0, 0, 0, -27*I, -27*J]).minimal_model()
def modele(E, e2, sg):
    # C : intersection de deux quadriques dans P^3, coordonnees (m:n:p:w)
    M = 2*e2
    c = 4*sg*E
    Qa = M*n^2 - 16*(M-2)*p^2 + 16*sg*m*p - 16*w^2
    Qb = n*p - c*m*p - E*m^2 - 2*sg*w^2
    F = (x*hess(Qa) - hess(Qb)).det()
    return F, ell(F)
def G_int(E, M, sg, mm, ss):
    P = E*mm*mm + 2*sg
    return (M*ss*ss*(ss + 4*sg*E*mm)**2 - 16*(M-2)*P*P
            + 16*sg*mm*ss*P - 16*ss*ss)
triples = []
for E in range(8, 41, 4):
    for e2 in range(4, (5*E)//4 + 2, 4):
        if e2 != E and 4*e2 < 5*E + 4:
            for sg in (1, -1):
                triples.append((E, e2, sg))
import sys
pari.allocatemem(4*10^9)
pari.default("realprecision", 300)
part=int(sys.argv[1]); npart=int(sys.argv[2])
for idx,(E,e2,sg) in enumerate(triples):
    if idx%npart!=part: continue
    F,JJ=modele(E,e2,sg)
    out=None
    for eff in (0,3,6,10):
        try:
            alarm(1800); r=JJ.pari_curve().ellrank(eff); cancel_alarm()
            out=(int(r[0]),int(r[1]),len(r[3]),"pari%d"%eff)
            if out[0]==out[1] and out[2]>=out[0]: break
        except BaseException as er:
            cancel_alarm(); out=("err",str(er)[:50],eff)
    if not (isinstance(out[0],int) and out[0]==out[1] and out[2]>=out[0]):
        try:
            alarm(9000); C=JJ.mwrank_curve(); C.two_descent(verbose=False, second_limit=12)
            out2=(int(C.rank()),int(C.rank_bound()),len(C.gens()),"mwrank"+("" if C.certain() else "?")); cancel_alarm()
            if out2[0]==out2[1] or not isinstance(out[0],int): out=out2
        except BaseException as er:
            cancel_alarm()
    gens=[]
    try:
        if isinstance(out[0],int) and out[3].startswith("pari"): gens=[list(g) for g in JJ.pari_curve().ellrank(int(out[3][4:]))[3]]
    except BaseException: pass
    print((E,e2,sg),JJ.ainvs(),"->",out,"| gens",gens,flush=True)
