"""Find Latin squares of order 4 whose products sum to zero modulo 4 (used in Lemma 4.4).

Prints two and three pairs (L_d, M_d), written row by row, with sum of L_d M_d = 0 (mod 4).
Exhaustive over all products of two Latin squares of order 4. Requires NumPy.
Written by the AI system Claude (Anthropic).
"""
import itertools,numpy as np
q=4;P=list(itertools.permutations(range(q)));L=[]
def go(R):
    if len(R)==q:L.append(R);return
    for p in P:
        if all(p[c]!=r[c] for r in R for c in range(q)):go(R+[p])
go([]);L=np.array(L);w=np.array([q**k for k in range(16)],dtype=np.int64);S={}
for i,A in enumerate(L):
    for j,k in enumerate((np.einsum('ij,njl->nil',A,L)%q).reshape(len(L),-1).dot(w)):S.setdefault(int(k),(i,j))
K=sorted(S);D=(np.array(K,dtype=np.int64)[:,None]//w)%q
f=lambda ks:[tuple(L[t].tolist() for t in S[k]) for k in ks]
for k,d in zip(K,D):
    n=int(((-d)%q).dot(w))
    if n in S:two=f([k,n]);break
def three():
    for k,d in zip(K,D):
        for k2,n in zip(K,((-d-D)%q).dot(w)):
            if int(n) in S:return f([k,k2,int(n)])
s=lambda X:[tuple(''.join(''.join(map(str,r)) for r in M) for M in p) for p in X]
print("TWO4 =",s(two));print("THREE4 =",s(three()))
