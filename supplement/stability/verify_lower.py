"""Polynomial construction in all three barycentric coordinates.
Exact degree-four Bernstein coefficients over [0,9/40000], larger than required.
No dependence on the upper-bound checker or the supplied manuscript scripts.
"""
from itertools import combinations,permutations
from math import comb
from field13 import F,Q,g,c,require,coerce

T=Q(9,40000)
require(0<Q('3.303')-c<T,'interval')
def poly(*v):
    require(len(v)<=5,'degree')
    return tuple(map(coerce,v))+(F(),)*(5-len(v))
def add(*v):
    return tuple(sum(col,F()) for col in zip(*v,strict=True))
def times(s,v):
    return tuple(s*a for a in v)
def sub(a,b):
    return add(a,times(-1,b))
def mul(a,b):
    r=[F() for _ in range(9)]
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            if x and y:
                r[j+k]=r[j+k]+x*y
    require(not any(r[5:]),'no truncation')
    return tuple(r[:5])
def sq(a):
    return mul(a,a)
def sqdist(p,q):
    return times(Q(1,2),add(*(sq(sub(a,b)) for a,b in zip(p,q,strict=True))))
def bernstein(p):
    return tuple(sum((v*T**k*Q(comb(j,k),comb(4,k)) for k,v in enumerate(p[:j+1])),F()) for j in range(5))
def nonnegative(p,tag,strict=False):
    b=bernstein(p)
    require(all((v>0 if strict else v>=0) for v in b),('Bernstein',tag,list(map(str,b))))
    # Check the conversion by expansion in the ordinary power basis.
    for k in range(5):
        z=sum(b[j]*comb(4,j)*comb(4-j,k-j)*(-1)**(k-j) for j in range(k+1))
        require(z==p[k]*T**k,('basis identity',tag,k))

zero=poly()
one=poly(1)
t=poly(0,1)
W=poly(c,1)
H=times(Q(1,2),W)
r=(c-1)/2
A=poly(0,2,3)
U=poly(r,3*r/c)
V=poly(Q(1,2),(c-Q(3,2))/c)
require(add(U,sub(one,V))==H,'medial edge')
# Reference array generated independently from the table at c.
reference={1:(0,0),3:(0,1),4:(c,0),6:(c-1,0),7:(0,c),9:(1,c-1),
           10:(c/2,r),11:(Q(1,2),c/2),12:(r,Q(1,2))}
def to3(x,y):
    return x,y,sub(W,add(x,y))
P={1:to3(A,zero),3:to3(zero,add(one,t)),4:to3(W,zero),6:to3(sub(W,one),zero),
   7:to3(zero,W),9:to3(one,sub(W,one)),10:to3(H,U),11:to3(V,H),12:to3(U,sub(one,V))}
base={i:to3(times(x/c,W),times(y/c,W)) for i,(x,y) in reference.items()}
require(all(any(tuple(q[k] for k in perm)==(zero,zero,W) for q in base.values())
            for perm in permutations(range(3))),'all orientations contain origin')
expected={1:(A,zero),3:(zero,times((c-1)/c,t)),4:(zero,zero),6:(times(1/c,t),zero),
          7:(zero,zero),9:(times(-1/c,t),times(1/c,t)),10:(zero,times((c-1)/c,t)),
          11:(times((c-2)/c,t),zero),12:(times((c-1)/c,t),times(-(c-1)/c,t))}
nonnegative(sub(A,t),'A >= t')
nonnegative(sub(sub(one,t),A),'vacated vertex gap',True)
for i,p in P.items():
    require(add(*p)==W,('sum',i))
    require(tuple(u[0] for u in p)==tuple(u[0] for u in base[i]),('base',i))
    for k,u in enumerate(p):
        nonnegative(u,('container',i,k))
        if i>=10:
            nonnegative(sub(H,u),('medial',i,k))
    if i<10:
        nonnegative(sub(max(p,key=lambda u:u[0]),H),('outer',i),True)
    require(tuple(sub(p[k],base[i][k]) for k in (0,1))==expected[i],('offset',i))
    if i==1:
        require(sqdist(p,base[i])==sq(A),'corner distance')
    else:
        nonnegative(sub(sq(t),sqdist(p,base[i])),('identity matching',i))
        nonnegative(sub(sqdist(p,(zero,zero,W)),sq(sub(one,t))),('distance to origin',i))
    print('Membership and matching passed for label',i)

slopes={(4,6):0,(7,9):0,(3,11):0,(6,12):0,(9,10):0,(9,11):0,(10,11):0,
        (3,12):(3+g)/4,(6,10):g/2,(11,12):g/2,(10,12):13*(g-3)/4}
quadratic={(4,6):0,(7,9):0,(3,11):(33-9*g)/2,(6,12):(33-9*g)/2,
           (9,10):(33-9*g)/2,(9,11):(33-9*g)/2,(10,11):(33-9*g)/2,
           (3,12):(47-12*g)/2,(6,10):(79-21*g)/4,(11,12):(79-21*g)/4,
           (10,12):(235-63*g)/4}
require(set(quadratic)==set(slopes),'contact table labels')
contacts=set()
noncontacts=[]
for i,j in combinations(sorted(P),2):
    d=sqdist(P[i],P[j])
    gap=sub(d,one)
    nonnegative(gap,('distance',i,j))
    if not gap[0]:
        contacts.add((i,j))
        if (i,j)==(1,3):
            require(gap==poly(0,0,0,9,9),'exceptional contact')
        else:
            require(gap[1]==slopes[(i,j)] and gap[2]==quadratic[(i,j)] and gap[2]>=0 and not any(gap[3:]),('contact coefficients',i,j))
    else:
        noncontacts.append(d[0])
        require(d[0]>2 and d[0]>=(5+g)/4,('noncontact',i,j))
    print((i,j),'gap coefficients:',', '.join(map(str,gap)))
require(contacts==set(slopes)|{(1,3)} and len(noncontacts)==24,'all pairs')
require(min(noncontacts)==(5+g)/4,'exact closest noncontact')
require((1+2*(2*T+3*T*T))**2<2,'noncontact margin')
print('PASS all 36 distances over the full interval by exact Bernstein inequalities.')
print('PASS all contacts, minimum noncontact, nine offsets and six origin checks.')
