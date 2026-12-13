# exploration: adjoint isospectrality of finite-order elements via Kac coordinates
import sys, itertools
from collections import defaultdict
def cartan(t, r):
    A=[[2 if i==j else 0 for j in range(r)] for i in range(r)]
    def e(i,j,a=-1,b=-1): A[i][j]=a; A[j][i]=b
    if t=='A':
        for i in range(r-1): e(i,i+1)
    elif t=='B':
        for i in range(r-1): e(i,i+1)
        A[r-2][r-1]=-2
    elif t=='C':
        for i in range(r-1): e(i,i+1)
        A[r-1][r-2]=-2
    elif t=='D':
        for i in range(r-2): e(i,i+1)
        e(r-3,r-1)
    elif t=='E':
        # bourbaki: 1-3-4-5-6-7-8, 2-4
        e(0,2); e(1,3); e(2,3)
        for i in range(3,r-1): e(i,i+1)
    elif t=='F':
        e(0,1); e(1,2); e(2,3); A[1][2]=-2
    elif t=='G':
        A[0][1]=-1; A[1][0]=-3
    return A
def pos_roots(A):
    r=len(A)
    # roots in simple-root coordinates; A[i][j]=<alpha_i^vee, alpha_j>? use convention a_ij = <alpha_j, alpha_i^vee>
    roots={tuple(1 if i==j else 0 for i in range(r)) for j in range(r)}
    frontier=list(roots)
    while frontier:
        new=[]
        for b in frontier:
            for i in range(r):
                # p-q = -<b,alpha_i^vee>; compute string
                pair=sum(b[j]*A[i][j] for j in range(r))
                # q: how far down b - k alpha_i is root
                q=0; c=list(b)
                while True:
                    c[i]-=1
                    if tuple(c) in roots: q+=1
                    else: break
                p=q-pair
                if p>0:
                    c=list(b); c[i]+=1; c=tuple(c)
                    if c not in roots: roots.add(c); new.append(c)
        frontier=new
    return sorted(roots,key=lambda v:(sum(v),v))
def kac(marks,n):
    r=len(marks)
    def rec(i,rem):
        if i==r:
            yield (rem,) ; return   # s0 = rem (mark 1)
        for s in range(rem//marks[i]+1):
            for rest in rec(i+1,rem-s*marks[i]): yield (s,)+rest
    for v in rec(0,n):
        yield v  # (s1..sr,s0)
def spectrum(pr,s,n):
    m=[0]*n
    for b in pr:
        k=sum(x*y for x,y in zip(b,s))%n
        m[k]+=1; m[(-k)%n]+=1
    return tuple(m)
if __name__=="__main__":
    t=sys.argv[1]; r=int(sys.argv[2]); N=int(sys.argv[3])
    A=cartan(t,r); pr=pos_roots(A); marks=pr[-1]
    print(t,r,"npos",len(pr),"marks",marks)
    for n in range(2,N+1):
        d=defaultdict(list)
        cnt=0
        for v in kac(marks,n):
            s=v[:-1]; cnt+=1
            d[spectrum(pr,s,n)].append(v)
        coll=[g for g in d.values() if len(g)>1]
        print("n",n,"classes",cnt,"collision groups",len(coll), coll[:3])
