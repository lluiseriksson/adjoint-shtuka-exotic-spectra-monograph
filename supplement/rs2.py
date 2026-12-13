import sys
from math import gcd
from collections import defaultdict
from rs import cartan,pos_roots,kac,spectrum
def affine(A,marks):
    r=len(A)
    # extended cartan on indices 0..r with index r = affine node (alpha_0=-theta); a[i][j]=<alpha_j,alpha_i^vee>
    # A[i][j] in rs.py is used as pair=sum b[j]*A[i][j] = <b,alpha_i^vee> so A[i][j]=<alpha_j,alpha_i^vee>
    # need <alpha_0,alpha_i^vee> = -sum_j marks[j]A[i][j]; <alpha_j,alpha_0^vee> = -<alpha_j,theta^vee>
    # theta^vee = sum comarks_i alpha_i^vee ; comarks = marks_i * |alpha_i|^2/|theta|^2
    # symmetrize: find d_i with d_i A[i][j] sym: |alpha_i|^2 prop to d_i where A[i][j]*d_j... compute lengths by BFS
    L=[None]*r; L[0]=1
    from fractions import Fraction
    L[0]=Fraction(1)
    ch=True
    while ch:
        ch=False
        for i in range(r):
            for j in range(r):
                if L[i] is not None and L[j] is None and A[i][j]!=0:
                    # <aj,ai^vee>=2(aj,ai)/(ai,ai)=A[i][j]; <ai,aj^vee>=A[j][i] => |aj|^2/|ai|^2 = A[i][j]/A[j][i]
                    L[j]=L[i]*Fraction(A[i][j],A[j][i]); ch=True
    # theta long: |theta|^2 = max L
    Lt=max(L)
    com=[marks[i]*L[i]/Lt for i in range(r)]
    assert all(c.denominator==1 for c in com)
    com=[int(c) for c in com]
    E=[[0]*(r+1) for _ in range(r+1)]
    for i in range(r):
        for j in range(r): E[i][j]=A[i][j]
        E[i][r]=-sum(marks[j]*A[i][j] for j in range(r))       # <alpha_0, alpha_i^vee>
        E[r][i]=-sum(com[k]*A[k][i] for k in range(r))          # <alpha_i, alpha_0^vee>
    E[r][r]=2
    return E
def reduce(E,s):
    s=list(s); r1=len(s)
    while True:
        for i in range(r1):
            if s[i]<0:
                si=s[i]
                for j in range(r1): s[j]-=E[i][j]*si
                break
        else: return tuple(s)
def power(E,marks,v,k,n):
    s=[(k*x) for x in v[:-1]]
    s0=n-sum(m*x for m,x in zip(marks,s))
    return reduce(E,s+[s0])
if __name__=="__main__":
    t=sys.argv[1]; r=int(sys.argv[2]); N0=int(sys.argv[3]); N=int(sys.argv[4])
    A=cartan(t,r); pr=pos_roots(A); marks=pr[-1]; E=affine(A,marks)
    for n in range(N0,N+1):
        d=defaultdict(list); cnt=0
        for v in kac(marks,n):
            if gcd(n,*v)!=1: continue   # exact order n
            cnt+=1
            d[spectrum(pr,v[:-1],n)].append(v)
        ng=0; ex=[]
        for g in d.values():
            if len(g)<2: continue
            # partition by galois orbits
            orbs=[]; seen=set()
            for v in g:
                if v in seen: continue
                o={power(E,marks,v,k,n) for k in range(1,n) if gcd(k,n)==1}
                assert v in o
                seen|=o; orbs.append(sorted(o&set(g)))
            if len(orbs)>1: ng+=1; ex.append([o[0] for o in orbs])
        print("n",n,"classes",cnt,"multi",sum(1 for g in d.values() if len(g)>1),"nonGalois groups",ng,ex[:4],flush=True)
