"""Certificates for the normalized wall/contact inequalities, with all 54 signs.
Independently builds cyclic reference coordinates. No optimizer is used at replay.
"""
from itertools import combinations
from pathlib import Path
import json
from field13 import Q,F,g,c,require

def rot(u):
    return u[2],u[0],u[1]
def sub(u,v):
    return tuple(a-b for a,b in zip(u,v,strict=True))
def add(u,v):
    return tuple(a+b for a,b in zip(u,v,strict=True))
def times(q,u):
    return tuple(q*a for a in u)
def dot(u,v):
    return sum((a*b for a,b in zip(u,v,strict=True)),F())/2

# Rows in the 18 free displacement coordinates. z=-x-y.
S={}
seeds=[((1,4,7),(F(),F(),c)),((3,6,9),(F(),F(1),c-1)),
       ((11,12,10),(F(Q(1,2)),c/2,(c-1)/2))]
for cycle,seed in seeds:
    for i in cycle:
        S[i]=seed
        seed=rot(seed)
    require(seed==S[cycle[0]],'cycle')
    require(sum(seed)==c,'barycentric')
I=sorted(S)
E=[tuple(F(int(k==j)) for k in range(18)) for j in range(18)]
Z={i:(E[2*j],E[2*j+1],times(-1,add(E[2*j],E[2*j+1]))) for j,i in enumerate(I)}
def project(e,i):
    return tuple(dot(e,col) for col in zip(*Z[i]))
rows={}
for i,j in combinations(I,2):
    e=sub(S[j],S[i])
    require(dot(e,e)>=1,'base separation')
    if dot(e,e)==1:
        rows[f'C{i}_{j}']=(sub(project(e,i),project(e,j)),F(1))
for i in I:
    for axis,f,p in zip('xyz',Z[i],S[i]):
        require(p>=0 and (i<10 or 2*p<=c),'base walls')
        if p==0:
            rows[f'W{i}{axis}']=(times(-1,f),F())
        if i>=10 and 2*p==c:
            rows[f'M{i}{axis}']=(f,F())
require([sum(name.startswith(t) for name in rows) for t in 'CWM']==[12,9,3],'row counts')
print('System from geometry:',*rows)
def weights(names,target):
    # Solve transposed rows times coefficients = target by exact elimination.
    mat=[list(row) for row in zip(*(rows[u][0] for u in names),target)]
    for col in range(len(names)):
        pivot=next(k for k in range(col,18) if mat[k][col])
        mat[col],mat[pivot]=mat[pivot],mat[col]
        mat[col]=[x/mat[col][col] for x in mat[col]]
        for j in range(18):
            if j!=col and mat[j][col]:
                mat[j]=[a-mat[j][col]*b for a,b in zip(mat[j],mat[col])]
    w=[mat[k][-1] for k in range(len(names))]
    require(all(a>=0 for a in w),'negative weight')
    # Recheck every original coordinate without relying on the solver.
    for k in range(18):
        require(sum(a*rows[u][0][k] for u,a in zip(names,w))==target[k],('dual identity',k))
    return w
cert=json.loads(Path(__file__).with_name('dual_supports.json').read_text())
targets={pm+str(i)+axis:times(sign,vec) for i in I for axis,vec in zip('xyz',Z[i])
         for pm,sign in (('+',1),('-',-1))}
require(set(cert)==set(targets) and len(targets)==54,'target list')
maxima={}
for name,vec in targets.items():
    ns=cert[name]
    coeff=weights(ns,vec)
    b=sum(x*rows[y][1] for x,y in zip(coeff,ns))
    require(b<=2*c and b>=0,('invalid bound',name))
    i=int(name[1:-1])
    maxima[i]=max(maxima.get(i,F()),b)
    print(name,'<=',str(b),'using',','.join(ns))
for labels,_ in seeds:
    a=[maxima[i] for i in labels]
    require(a[0]==a[1]==a[2],'rotational consistency')
    print('Class',labels,'largest certified RHS',a[0])
require(max(maxima.values())==2*c and max(maxima[i] for i in set(I)-{1,4,7})<4,'maxima')
print('PASS all 54 signed coordinate upper bounds. No optimizer required.')

# Standalone check for the scalar estimates in the stability proof.
L=(2*c-3)/4
K=c/4
M=(c-3)/4
D=Q(59,100)
require(L*(c-1)==2+M and K*(c-1)==1+L,'field identities')
require(3*(c-2)/(8*K)>D and 1+M*(c-1)<L*(c-1),'q')
s=8*(2+M+L)/(3*(c-1))
p=(1+(L+M)*(c-1))/(D*L+Q(3,8))
require(s<Q('3.5') and p<Q('3.6'),'s and p')
for t in (Q('3.5'),Q('3.6')):
    require((c-1)**2+3*t*t/4<16,'noncorner bound')
require(4<2*c,'corner dominates')
h=c/2
r=(c-1)/2
a=(F(Q(1,2)),h-1,Q(1,2)-h)
b=(r,F(Q(-1,2)),Q(1,2)-r)
require(sub(S[11],S[3])==sub(S[9],S[11])==a and sub(S[10],S[11])==b,'edges')
# Two basis vectors suffice for any projected linear identity at each point.
for tint,norm in ((F(1),F()),(F(),F(1))):
    u=q=tint
    t=p=norm
    v3=(t,u-t/2,-u-t/2)
    v9=rot(rot(v3))
    v11=(q+p/2,-p,-q+p/2)
    v10=rot(rot(v11))
    require(dot(a,v3)==L*u+3*t/8,'a3')
    require(dot(a,v9)==-M*u-3*(c-1)*t/8,'a9')
    require(dot(a,v11)==K*q-3*(c-2)*p/8,'a11')
    require(dot(b,v11)==L*q+3*p/8,'b11')
    require(dot(b,v10)==-M*q-3*(c-1)*p/8,'b10')
W=Q('3.303')
d=Q('.000225')
require(0<W-c<d,'endpoint')
require(1-4*W*Q(1,25)>0 and 2/(1-4*W*Q(1,25))<26,'independent start')
for v,vnext in [(26,Q('2.17')),(Q('2.17'),Q('2.014'))]:
    require(1-4*W*v*d>0 and 2/(1-4*W*v*d)<vnext,'bootstrap')
require(4*W*Q('2.014')**2<54,'remainder')
print('PASS identities, projection signs, numerical bounds and both bootstrap steps.')

# Feasible tangent obtained by differentiating the explicit construction at t=0
# after subtracting the moving reference, with lambda=t/c as the parameter.
tangent={1:(2*c,0),3:(0,c-1),4:(0,0),6:(1,0),7:(0,0),9:(-1,1),
         10:(0,c-1),11:(c-2,0),12:(c-1,1-c)}
v=[u for i in I for u in tangent[i]]
for name,(row,rhs) in rows.items():
    require(sum(a*b for a,b in zip(row,v,strict=True))<=rhs,('tangent',name))
require(max(x*x+x*y+y*y for x,y in tangent.values())==4*c*c,'sharp linear bound')
print('PASS the linear bound 2c is attained by a feasible tangent at vertex 1.')
# Additional narrow margins stated for the optional check.
require(8*(2+M+L)/(3*(c-1))<Q('3.448'),'outer estimate')
require(3*(c-2)/(8*K)>Q('.591'),'medial slope')
require((1+(L+M)*(c-1))/(D*L+Q(3,8))<Q('3.584'),'medial estimate')
require((c-1)**2+Q(3,4)*Q('3.5')**2<Q('14.491'),'outer norm')
require((c-1)**2+Q(3,4)*Q('3.6')**2<Q('15.023'),'medial norm')
require(4*W*Q('2.014')**2==Q('53.590461552') and 2/(1-4*W/25)<Q('4.242'),'constants')
print('PASS additional rational estimates.')
