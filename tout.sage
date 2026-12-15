# Calcul complet des 110 courbes Q1 = 0 (alpha1 = 2, cas 1, E <= 40)
# Usage : sage tout.sage rangs      (parties A, B, D)
#         sage tout.sage recherche  (partie C)
import sys, time
from math import gcd
from cysignals.alarm import alarm, cancel_alarm

def out(*a):
    print(*a, flush=True)

partie = sys.argv[1] if len(sys.argv) > 1 else "rangs"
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
out("nombre de courbes :", len(triples))

def rang(JJ):
    best = None
    for eff in (0, 3):
        try:
            alarm(120)
            res = JJ.pari_curve().ellrank(eff)
            cancel_alarm()
            best = (int(res[0]), int(res[1]), list(res[3]), "pari(effort %d)" % eff)
            if best[0] == best[1] and len(best[2]) == best[0]:
                return best
        except BaseException as err:
            cancel_alarm()
            out("    pari effort", eff, ":", str(err)[:60])
    try:
        alarm(300)
        C = JJ.mwrank_curve()
        C.two_descent(verbose=False)
        r, Rb, g = int(C.rank()), int(C.rank_bound()), C.gens()
        cancel_alarm()
        return (r, Rb, g, "mwrank" + ("" if C.certain() else " (incertain)"))
    except BaseException as err:
        cancel_alarm()
        out("    mwrank :", str(err)[:60])
    return best

if partie == "rangs":
    out("=== PARTIE A : rangs des 110 jacobiennes ===")
    tab = {}
    for (E, e2, sg) in triples:
        F, JJ = modele(E, e2, sg)
        lisse = (F.degree() == 4 and F.discriminant() != 0)
        tor = JJ.torsion_order()
        res = rang(JJ)
        tab[(E, e2, sg)] = (JJ, tor, res)
        out((E, e2, sg), JJ.ainvs())
        out("    lisse", lisse, "| torsion", tor)
        if res is None:
            out("    rang : ECHEC de toutes les methodes")
        else:
            out("    rang", (res[0], res[1]), "|", res[3], "| nb gens", len(res[2]))
            out("    gens", res[2])
        out("    temps ecoule %.0f s" % (time.time() - t0))

    out("=== PARTIE D : symetrie E <-> |e2| ===")
    for (E, e2, sg) in triples:
        if e2 > E and (e2, E, sg) in tab:
            J1 = tab[(E, e2, sg)][0]
            J2 = tab[(e2, E, sg)][0]
            if sg == -1:
                ok = J1.is_isomorphic(J2)
            else:
                ok = J1.is_isomorphic(J2.quadratic_twist(-1))
            out((E, e2), "sigma", sg, ":", ok)

    out("=== PARTIE B : courbes de rang 0 ===")
    for (E, e2, sg) in triples:
        JJ, tor, res = tab[(E, e2, sg)]
        if res is None or res[1] != 0:
            continue
        if tor == 1:
            out((E, e2, sg), ": rang 0, torsion 1 -> AUCUNE solution (involution)")
            continue
        out((E, e2, sg), ": rang 0, torsion", tor, "-> recherche des points")
        Mi, ci, B = 2*e2, 4*sg*E, 100
        for pp in range(1, B+1):
            for mm in range(-B, B+1):
                for ww in range(-B, B+1):
                    if gcd(gcd(mm, ww), pp) != 1:
                        continue
                    N = E*mm*mm + 2*sg*ww*ww + ci*mm*pp
                    v = (Mi*N*N - 16*(Mi-2)*pp**4
                         + 16*sg*mm*pp**3 - 16*ww*ww*pp*pp)
                    if v == 0:
                        out("    point (m,n,p,w) =", (mm, QQ(N)/pp, pp, ww))

    out("=== BILAN ===")
    nb0 = sum(1 for k in tab if tab[k][2] is not None and tab[k][2][1] == 0)
    nbp = sum(1 for k in tab if tab[k][2] is not None and tab[k][2][0] == tab[k][2][1] > 0)
    nbi = sum(1 for k in tab if tab[k][2] is not None and tab[k][2][0] != tab[k][2][1])
    nbe = sum(1 for k in tab if tab[k][2] is None)
    out("rang 0 :", nb0, "| rang > 0 prouve :", nbp, "| indecis :", nbi, "| echec :", nbe)

if partie == "recherche":
    KMAX = 10^6
    out("=== PARTIE C : recherche exhaustive en k <=", KMAX, "===")
    found = []
    for (E, e2, sg) in triples:
        Ei, Mi, si = int(E), int(2*e2), int(sg)
        for k in range(1, int(KMAX) + 1, 2):
            N0 = Ei*k*k + 2*si
            for h in divisors(N0):
                sv = int(N0 // h)
                if sv <= 4*k:
                    break
                if sv % 4 != 2:
                    continue
                mv = sv + k
                if mv < 101 or mv % 2 == 0:
                    continue
                if G_int(Ei, Mi, si, mv, sv) == 0:
                    found.append((E, e2, sg, mv, sv, k))
                    out("    POINT TROUVE", (E, e2, sg, mv, sv, k))
        out((E, e2, sg), "termine, temps %.0f s" % (time.time() - t0))
    out("points entiers trouves :", found)

out("fin, temps total %.0f s" % (time.time() - t0))
