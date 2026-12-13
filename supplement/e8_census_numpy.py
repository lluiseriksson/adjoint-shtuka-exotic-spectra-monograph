import sys, numpy as np
from math import gcd
from collections import defaultdict
from rs import cartan,pos_roots
from rs2 import affine,reduce
t=sys.argv[1]; r=int(sys.argv[2])
A=cartan(t,r); pr=pos_roots(A); marks=pr[-1]; E=affine(A,marks)
R=np.array(pr,dtype=np.int64).T  # r x npos
def kacs(n):
    out=[]
    def rec(i,rem,cur):
        if i==r:
            out.append(cur+[rem]); return
        for s in range(rem//marks[i]+1): rec(i+1,rem-s*marks[i],cur+[s])
    rec(0,n,[]); return np.array(out,dtype=np.int64)
def power(v,k,n):
    s=[int(k*x) for x in v[:-1]]
    return reduce(E,s+[n-sum(m*x for m,x in zip(marks,s))])
for n in range(int(sys.argv[3]),int(sys.argv[4])+1):
    K=kacs(n)
    g=np.gcd.reduce(K,axis=1); K=K[np.gcd(g,n)==1]
    d=defaultdict(list)
    CH=200000
    for a in range(0,len(K),CH):
        V=(K[a:a+CH,:r]@R)%n
        V=np.minimum(V,n-V).astype(np.uint8); V.sort(axis=1)
        for i in range(len(V)): d[V[i].tobytes()].append(a+i)
    multi=0; ng=0; ex=[]
    for grp in d.values():
        if len(grp)<2: continue
        multi+=1
        vs=[tuple(int(c) for c in K[i]) for i in grp]
        o={power(vs[0],k,n) for k in range(1,n) if gcd(k,n)==1}
        if not set(vs)<=o: ng+=1; ex.append(vs)
    print(t,r,"n",n,"classes",len(K),"isospectral groups",multi,"non-Galois",ng,ex[:2],flush=True)
