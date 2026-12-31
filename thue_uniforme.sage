# Points entiers des courbes C(alpha1,E,M,sigma) par reduction a des equations de Thue.
# Usage : sage thue_uniforme.sage PART NPART   (alpha1 = 2, cas 1, E <= 40 : 110 triplets)
import sys, time, os, subprocess
def signaler(ligne):
    # depose la ligne en commentaire de l'issue 1 quand on tourne sur GitHub Actions
    if os.environ.get("GH_TOKEN") and os.environ.get("GITHUB_REPOSITORY"):
        try:
            subprocess.run(["gh","api","repos/%s/issues/1/comments"%os.environ["GITHUB_REPOSITORY"],"-f","body="+ligne],capture_output=True,timeout=60)
        except Exception:
            pass
def formes(A,E,M,sg):
    S.<a,b>=ZZ[]
    q1 = -4*sg*A*b*((M-1)*a + 2*sg*(A*E+sg)*b)
    q2 = -2*sg*A*(M-2)*a^2 - 8*A*(A*E+sg)*a*b + 8*A^2*E*b^2
    q3 = M*a^2 + 4*sg*A*E*b^2
    c=2*A*sg*E
    f = (q2-c*q1)*q3 - E*q1^2          # f = H(q1,q2,q3)
    X = (M+sg*A*E)*(A*E*M+sg)
    Delta = abs(64*A^2*X*gcd(gcd(M,4*A*E),8*A^2))
    return S,q1,q2,q3,f,c,Delta
def D_(A,E,M,sg,m,n,p):
    c=2*A*sg*E
    return M*n^2 - 4*A^2*(M-2)*p^2 + 8*A*sg*m*p - 4*A*sg*(n-c*m)*p + 4*A*sg*E*m^2
# Elagage local des d (valide car (m,n,p1) est primitif : H(m,n,p1)=2*sigma) : d = pgcd(q1,q2,q3)(a,b) exactement (a,b premiers entre eux)
# et f(a,b) = 2*sg*d^2 ; si l < borne_p (p1 > borne_p premier), v_l(q3) = v_l(d).
def vals_possibles(q1,q2,q3,f,l,e,borne_p=25000):
    S=f.parent(); a,b=S.gens()
    v2=1 if l==2 else 0
    useq3 = l<borne_p
    res=set()
    # deux cartes : (x:1), x dans Z_l ; (1:y), y dans l Z_l
    cartes=[]
    R=PolynomialRing(ZZ,'t'); t=R.gen()
    cartes.append(([R(g.subs(a=t,b=1)) for g in (q1,q2,q3,f)], [(x,1) for x in range(l)]))
    cartes.append(([R(g.subs(a=1,b=t)) for g in (q1,q2,q3,f)], [(0,1)]))
    jmax=2*e+v2+3
    def vv(n,j):
        if n%(l^j)==0: return None
        return ZZ(n).valuation(l)
    for G,init in cartes:
        pile=[(x0,j) for (x0,j) in init]
        while pile:
            x0,j=pile.pop()
            V=[vv(g(x0),j) for g in G]
            qd=[x for x in V[:3] if x is not None]
            stat=None
            if qd:
                v=min(qd)
                # min determine seulement si les q non determines sont >= j > v : oui
                if useq3 and V[2]!=v: stat=False
                elif V[3] is None:
                    stat = False if j > v2+2*v else None
                else:
                    stat = (V[3]==v2+2*v)
                if stat is True: res.add(v); continue
                if stat is False: continue
            if j>jmax: raise ValueError("profondeur",l,x0,j)
            for s in range(l): pile.append((x0+s*l^j,j+1))
    return sorted(res)

def candidats(q1,q2,q3,f,Delta,borne_p=25000):
    F=factor(Delta); Vs=[]
    for l,e in F:
        Vl=vals_possibles(q1,q2,q3,f,l,e,borne_p)
        Vl=[v for v in Vl if v<=e]
        Vs.append((l,Vl))
    import itertools
    ds=[prod(l^v for (l,_),v in zip(Vs,c)) for c in itertools.product(*[V for _,V in Vs])]
    return sorted(ds),Vs

def resout(A,E,M,sg,flag=1,elague=False):
    t0=time.time()
    S,q1,q2,q3,f,c,Delta=formes(A,E,M,sg)
    a,b=S.gens()
    cont=gcd(f.coefficients()); f1=S(f/cont)
    fa=f1.subs(b=1)
    if fa.degree()!=4: return ("degre",Delta,[],0)
    irr = len(f1.factor())==1 and f1.factor()[0][1]==1
    T=pari(fa).thueinit(flag)
    sols=set(); nk=0
    liste_d = candidats(q1,q2,q3,f,Delta)[0] if elague else divisors(Delta)
    for d in liste_d:
        k=2*sg*d^2
        if k%cont: continue
        nk+=1
        for ab in pari.thue(T,k//cont):
            aa,bb=ZZ(ab[0]),ZZ(ab[1]); fv=ZZ(f(aa,bb))
            if fv==0: continue
            l2=QQ(2*sg)/fv
            if not l2.is_square(): continue
            v=[ZZ(t(aa,bb)) for t in (q1,q2,q3)]
            for lam in (l2.sqrt(),-l2.sqrt()):
                w=[lam*t for t in v]
                if all(t in ZZ for t in w):
                    mm,nn,pp=[ZZ(t) for t in w]
                    assert D_(A,E,M,sg,mm,nn,pp)==0 and (nn-c*mm)*pp-E*mm^2==2*sg
                    sols.add((mm,nn,pp))
    return ("irreductible" if irr else "reductible",Delta,sorted(sols),time.time()-t0,len(liste_d))
if __name__=="__main__" or True:
    if len(sys.argv)>1 and sys.argv[1]=="controle":
        for P in [5,7]:
            print("F p1 =",P,resout(3,(P-1)//2,3*(P+1)//2,1),flush=True)
    elif len(sys.argv)>4 and sys.argv[1]=="courbe2":
        # tri local des d, puis GRH (rapide) et ensuite calcul certifie
        from cysignals.alarm import alarm, cancel_alarm
        pari.allocatemem(2^30, 12*2^30)
        E,e2,sg=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
        for fl,lab,dur in ((0,"GRH-elague",3600),(1,"inconditionnel-elague",17000)):
            try:
                alarm(dur); r=resout(2,E,2*e2,sg,fl,elague=True); cancel_alarm()
                ok=[s for s in r[2] if s[0]>=101]
                ligne=" ".join(map(str,[(E,e2,sg),lab,r[0],"Delta",r[1],"points",r[2],"avec m>=101 :",ok,"temps %.0fs"%r[3],"nb_d",r[4]]))
            except BaseException as er:
                cancel_alarm(); ligne=" ".join(map(str,[(E,e2,sg),lab,"INTERROMPU apres",dur,"s :",str(er)[:60]]))
            print(ligne,flush=True); signaler(ligne)
    elif len(sys.argv)>4 and sys.argv[1]=="courbe":
        from cysignals.alarm import alarm, cancel_alarm
        E,e2,sg=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
        fl=int(sys.argv[5]) if len(sys.argv)>5 else 1
        lab="inconditionnel" if fl==1 else "GRH"
        try:
            alarm(19000); r=resout(2,E,2*e2,sg,fl); cancel_alarm()
            ok=[s for s in r[2] if s[0]>=101]
            ligne=" ".join(map(str,[(E,e2,sg),lab,r[0],"Delta",r[1],"points",r[2],"avec m>=101 :",ok,"temps %.0fs"%r[3]]))
        except BaseException as er:
            cancel_alarm(); ligne=" ".join(map(str,[(E,e2,sg),lab,"INTERROMPU apres",19000,"s :",str(er)[:60]]))
        print(ligne,flush=True); signaler(ligne)
    elif len(sys.argv)>2:
        part=int(sys.argv[1]); npart=int(sys.argv[2])
        tr=[]
        for E in range(8,41,4):
            for e2 in range(4,(5*E)//4+2,4):
                if e2!=E and 4*e2<5*E+4:
                    for sg in (1,-1): tr.append((E,e2,sg))
        from cysignals.alarm import alarm, cancel_alarm
        for i,(E,e2,sg) in enumerate(tr):
            if i%npart!=part: continue
            for flag,lim,lab in ((0,1800,"GRH"),(1,5400,"inconditionnel")):
                try:
                    alarm(lim); r=resout(2,E,2*e2,sg,flag); cancel_alarm()
                    ok=[s for s in r[2] if s[0]>=101]
                    ligne=" ".join(map(str,[(E,e2,sg),lab,r[0],"Delta",r[1],"points",r[2],"avec m>=101 :",ok,"temps %.0fs"%r[3]]))
                    print(ligne,flush=True); signaler(ligne)
                except BaseException as er:
                    cancel_alarm(); ligne=" ".join(map(str,[(E,e2,sg),lab,"INTERROMPU apres",lim,"s :",str(er)[:60]]))
                    print(ligne,flush=True); signaler(ligne)
