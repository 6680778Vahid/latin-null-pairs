"""Find a null pair of Latin squares of order 12 (used in Lemma 4.6).

The residues modulo 3 are prescribed by vectors beta and gamma, given through the 3 x 3 table N
of joint frequencies. What remains is a problem modulo 4 for a 4 x 12 and a 12 x 4 matrix, which
is given to a constraint solver. Requires NumPy and OR-Tools (pip install ortools).
The solver may return a different pair from the one in the paper.
Written by the AI system Claude (Anthropic).
"""
from ortools.sat.python import cp_model
import itertools,numpy as np
def solve(N,tl):
    be=[];ga=[]
    for s in range(3):
        for t in range(3):be+=[s]*N[s][t];ga+=[t]*N[s][t]
    M=cp_model.CpModel();R=range
    X=[[[M.NewBoolVar('') for v in R(4)] for j in R(12)] for i in R(4)];Y=[[[M.NewBoolVar('') for v in R(4)] for l in R(4)] for j in R(12)]
    for j in R(12):
        for i in R(4):M.AddExactlyOne(X[i][j]);M.AddExactlyOne(Y[j][i])
        for v in R(4):M.AddExactlyOne(X[i][j][v] for i in R(4));M.AddExactlyOne(Y[j][l][v] for l in R(4))
    for g in R(3):
        for v in R(4):
            for i in R(4):M.AddExactlyOne(X[i][j][v] for j in R(12) if be[j]==g);M.AddExactlyOne(Y[j][i][v] for j in R(12) if ga[j]==g)
    for i in R(4):
        for l in R(4):
            T=[]
            for j in R(12):
                for s in R(1,4):
                    for t in R(1,4):
                        if s*t%4:
                            b=M.NewBoolVar('');M.AddBoolOr([X[i][j][s].Not(),Y[j][l][t].Not(),b]);M.AddImplication(b,X[i][j][s]);M.AddImplication(b,Y[j][l][t]);T.append(s*t%4*b)
            k=M.NewIntVar(0,9,'');M.Add(sum(T)==4*k)
    S=cp_model.CpSolver();S.parameters.max_time_in_seconds=tl;S.parameters.num_workers=2;r=S.Solve(M);print(N,S.StatusName(r),round(S.WallTime(),1),flush=True)
    if r in(2,4):
        x=[[next(v for v in R(4) if S.Value(X[i][j][v])) for j in R(12)] for i in R(4)];y=[[next(v for v in R(4) if S.Value(Y[j][l][v])) for l in R(4)] for j in R(12)];return be,ga,x,y
for N in ([[0,2,2],[2,1,1],[2,1,1]],[[4,0,0],[0,2,2],[0,2,2]],[[1,1,2],[1,2,1],[2,1,1]],[[1,2,1],[2,0,2],[1,2,1]]):
    if (N[1][1]+N[2][2]+2*(N[1][2]+N[2][1]))%3:print(N,"skip");continue
    z=solve(N,120)
    if z:
        be,ga,x,y=z;crt=lambda a,b:next(v for v in range(12) if v%3==a%3 and v%4==b)
        A=np.array([[crt(i//4+be[j],x[i%4][j]) for j in range(12)] for i in range(12)]);B=np.array([[crt(ga[j]+l//4,y[j][l%4]) for l in range(12)] for j in range(12)])
        f=set(range(12));ok=all(set(map(int,r))==f for Z in(A,A.T,B,B.T) for r in Z);print("Latin:",ok,"AB=0 mod 12:",not((A@B)%12).any());print(A.tolist());print(B.tolist());break
