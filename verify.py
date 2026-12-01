import itertools as it
import math
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment, milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix

# B07: independent assignment solver and brute force for one-edit and multi-edit.
def dry(w,k):return any(not any(w[s:s+k]) for s in range(len(w)-k+1))
def endpoints(A,c,k,allowed=None):
 A=np.array(A,bool);m,n=A.shape;slots=np.repeat(np.arange(n),c);assert len(slots)==m
 allowed=(~A) if allowed is None else (~A)&allowed
 risk=np.empty((m,m),int)
 for i in range(m):
  for j,t in enumerate(slots):
   row=A[i].copy();row[t]=True;risk[i,j]=dry(row,k)
 out=[]
 try:
  for sign in [1,-1]:
   rr,cc=linear_sum_assignment(np.where(allowed[:,slots],sign*risk,np.inf));out.append(int(risk[rr,cc].sum()))
 except ValueError:return None
 return tuple(out)
n=21;k=7;raw=np.ones((n,n),bool);t=np.arange(n);iso=(t+10)%n
for i in t:raw[i,(i//7)*7:(i//7+1)*7]=False;raw[i,iso[i]]=False
for tg,expected in [(t,0),(iso,21)]:
 A=raw.copy();assert not A[t,tg].any();A[t,tg]=True;assert np.all(A.sum(0)==14) and np.all(A.sum(1)==14);assert sum(dry(row,k) for row in A)==expected
assert endpoints(raw,np.ones(n,dtype=int),k)==(0,21)
A=np.array([[0,0,1,0],[0,1,0,0]],bool);assert endpoints(A,[1,0,0,1],2)==(0,2)
counts=[]
for perm in [(0,3),(3,0)]:
 W=A.copy();W[np.arange(2),perm]=True;counts.append(sum(dry(row,2) for row in W))
assert sorted(counts)==[0,2]
rng=np.random.default_rng(41527); feas=0; infeas=0
for _ in range(100):
 A=rng.random((4,6))<.4; c=np.bincount(rng.integers(0,6,4),minlength=6);slot=np.repeat(np.arange(6),c); vals=[]
 for perm in set(it.permutations(slot)):
  if A[np.arange(4),perm].any():continue
  W=A.copy();W[np.arange(4),perm]=True;vals.append(sum(dry(row,3) for row in W))
 target=(min(vals),max(vals)) if vals else None
 assert endpoints(A,c,3)==target
 if vals:feas+=1
 else:infeas+=1
print('B07 21x21 endpoints PASS; noncontiguous counts',sorted(counts),'; brute-force assignment',feas,infeas)
# B07 multiple edits: build and verify both MILP formulations on independently sampled tiny instances.
def multi(A,r,c,k,allowed,maximize):
 A=np.array(A,bool); m,n=A.shape; J=[[(i,s) for s in range(n-k+1) if not A[i,s:s+k].any()] for i in range(m)]; wins=[w for row in J for w in row]; nz=len(wins) if maximize else 0; N=m*n+m+nz; rows=[]; lo=[]; hi=[]
 def add(d,l,h): rows.append(d);lo.append(l);hi.append(h)
 for i in range(m):add({i*n+t:1 for t in range(n)},r[i],r[i])
 for t in range(n):add({i*n+t:1 for i in range(m)},c[t],c[t])
 if maximize:
  zmap={w:m*n+m+j for j,w in enumerate(wins)}
  for i in range(m):add({m*n+i:-1,**{zmap[w]:1 for w in J[i]}},0,0)
  for (i,s),z in zmap.items():
   for t in range(s,s+k):add({z:1,i*n+t:1},-np.inf,1)
 else:
  for i,s in wins:add({m*n+i:1,**{i*n+t:1 for t in range(s,s+k)}},1,np.inf)
 mat=lil_matrix((len(rows),N));
 for i,row in enumerate(rows):
  for j,v in row.items():mat[i,j]=v
 ub=np.ones(N);ub[:m*n]=((~A)&allowed).ravel();cost=np.zeros(N);cost[m*n:m*n+m]=-1 if maximize else 1
 result=milp(cost,integrality=np.ones(N),bounds=Bounds(np.zeros(N),ub),constraints=LinearConstraint(mat.tocsc(),lo,hi))
 if result.status==2:return None
 assert result.success
 W=A|np.rint(result.x[:m*n]).reshape(m,n).astype(bool)
 assert int(np.rint(result.x[m*n:m*n+m]).sum())==sum(dry(row,k) for row in W)
 return sum(dry(row,k) for row in W)
feas=0;infeas=0
for trial in range(60):
 m,n,k=3,5,2;A=rng.random((m,n))<.3;allow=rng.random((m,n))<.8;r=rng.integers(0,3,m);c=np.bincount(rng.integers(0,n,r.sum()),minlength=n)
 opts=[list(it.combinations(np.flatnonzero((~A[i])&allow[i]),int(r[i]))) for i in range(m)]; vals=[]
 for choices in it.product(*opts):
  if not np.array_equal(np.bincount([t for row in choices for t in row],minlength=n),c):continue
  W=A.copy()
  for i,row in enumerate(choices): W[i,list(row)]=True
  vals.append(sum(dry(row,k) for row in W))
 assert (multi(A,r,c,k,allow,False),multi(A,r,c,k,allow,True))==((min(vals),max(vals)) if vals else (None,None))
 if vals:feas+=1
 else:infeas+=1
print('B07 multi-edit MILP versus brute force',feas,infeas,'PASS')
