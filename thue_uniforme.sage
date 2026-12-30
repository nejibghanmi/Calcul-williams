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
def resout(A,E,M,sg,flag=1):
    t0=time.time()
    S,q1,q2,q3,f,c,Delta=formes(A,E,M,sg)
    a,b=S.gens()
    cont=gcd(f.coefficients()); f1=S(f/cont)
    fa=f1.subs(b=1)
    if fa.degree()!=4: return ("degre",Delta,[],0)
    irr = len(f1.factor())==1 and f1.factor()[0][1]==1
    T=pari(fa).thueinit(flag)
    sols=set(); nk=0
    for d in divisors(Delta):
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
    return ("irreductible" if irr else "reductible",Delta,sorted(sols),time.time()-t0)
if __name__=="__main__" or True:
    if len(sys.argv)>1 and sys.argv[1]=="controle":
        for P in [5,7]:
            print("F p1 =",P,resout(3,(P-1)//2,3*(P+1)//2,1),flush=True)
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
