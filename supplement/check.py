"""Nine points in twelve kites. Exact finite checks for the accompanying paper.
Run python3 check.py (standard library only). No floating point arithmetic.
The mesh localizes the four transition cases. The inequalities that then
settle them are proved in the text. The mesh never rounds an algebraic input.
"""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from collections import Counter

def check(ok, message):
    if not ok:
        raise ArithmeticError(str(message))

def average(*pts):
    sums = [sum(v) for v in zip(*pts)]
    check(all(x % len(pts) == 0 for x in sums), 'nonintegral subdivision')
    return tuple(x//len(pts) for x in sums)

def kites():
    v = [(0,0),(12,0),(0,12),(6,0),(0,6),(6,6)]
    out = {}
    for tri in [(0,3,4),(1,5,3),(2,4,5),(5,4,3)]:
        for j in range(3):
            a,b,c = (v[tri[(j+k)%3]] for k in range(3))
            out[len(out)+1] = (a,average(a,b),average(a,b,c),average(a,c))
    return out

K = kites()
def permutations_of_kites():
    lookup = {frozenset(poly):i for i,poly in K.items()}
    for ordering in permutations([0,1,2]):
        i,j,k = ordering
        def perm(x,y):
            z = (x,y,12-x-y)
            return z[i],z[j]
        m = {n:lookup[frozenset(perm(*p) for p in poly)] for n,poly in K.items()}
        check(set(m.values()) == set(K), 'not bijective')
        yield m
MAPS = list(permutations_of_kites())

def orbit(t):
    return {tuple(sorted(m[i] for i in t)) for m in MAPS}

def split(cell):
    a,b,c = cell
    u,v,t = average(a,b),average(b,c),average(c,a)
    return [(a,u,t),(b,v,u),(c,t,v),(u,v,t)]

def vertices(cells):
    # Try extreme vertices first for speed. Every vertex remains available.
    pts = sorted(set(p for cell in cells for p in cell))
    ends = [pts[0],pts[-1]]
    for key in (lambda p:p[1],lambda p:p[0]+p[1]):
        ends += [min(pts,key=key),max(pts,key=key)]
    return list(dict.fromkeys(ends+pts))

def possible(cell, other, mul, threshold):
    for x,y in cell:
        for u,v in other:
            a,b = x-u,y-v
            if (a*a+a*b+b*b)*mul >= threshold:
                return True
    return False

def search(holes, side, depth, ranges=None):
    # Side of the integer model equals N. A unit distance in physical
    # coordinates corresponds to N/side in this model.
    W = F(side)
    scale = 2**depth
    N = 12*scale
    mul = W.numerator**2
    threshold = (N*W.denominator)**2
    d = {}
    for i,poly in K.items():
        if i in holes:
            continue
        a,b,c,e = [(x*scale,y*scale) for x,y in poly]
        d[i] = [(a,a,a)] if i in (1,4,7) else [(a,b,c),(a,c,e)]
    check(len(d)==9,'label count')
    for level in range(depth+1):
        pending = set(d)
        while pending:
            j = min(pending)
            pending.remove(j)
            other = vertices(d[j])
            for i in d:
                if i==j:
                    continue
                kept = [cell for cell in d[i] if possible(cell,other,mul,threshold)]
                if not kept:
                    check(ranges is None, ('unexpected exclusion',holes,level))
                    return level
                if len(kept) < len(d[i]):
                    d[i] = kept
                    pending.add(i)
        if level < depth:
            for i in d:
                if i not in (1,4,7):
                    d[i] = [q for cell in d[i] for q in split(cell)]
    check(ranges is not None,('unresolved',holes))
    # If the true endpoint w lies between L and W, any packing at w
    # dilates to W. Every coordinate fraction p/N is unchanged.
    L,bounds = ranges
    for i,k,lo,hi in bounds:
        values = [(x,y,N-x-y)[k] for x,y in vertices(d[i])]
        check(100*F(L)*min(values) >= N*lo and 100*W*max(values) <= N*hi,
              ('bound',holes,i,k,lo,hi,min(values),max(values),N))
    print('Localized',holes, 'at',side, 'depth',depth, 'cells', [len(d[i]) for i in sorted(d)])

A = (2,6,10)
B = (2,9,11)
C = (2,5,8)
D = (2,5,11)
FIRST = {(1,10,11),(1,11,12),(2,10,11),(2,10,12),(2,11,12),(10,11,12)}
# Each line (i,k,l,h) means l/100 <= coordinate k of point i <= h/100.
# Coordinates are 0=x, 1=y, 2=z.
RA = [(8,0,0,4),(8,1,210,218),(9,2,0,4),(9,1,210,218),
      (11,0,94,106),(11,2,94,106),(11,1,113,118),(12,1,0,6)]
RB = [(3,0,0,4),(8,0,0,4),(6,1,0,4),(5,2,0,4),
      (6,0,224,230),(5,0,224,230),(12,0,110,116),(10,0,110,116),
      (12,1,48,68),(10,2,48,68)]
RC = [(6,0,224,232),(6,1,0,4),(9,1,224,232),(9,2,0,4),
      (10,0,162,166),(10,1,114,118),(10,2,48,54),
      (12,0,110,118),(12,1,48,56)]

def finite_checks():
    triples = set(combinations(K,3))
    reps = {min(orbit(t)) for t in triples}
    check(len(triples)==220 and len(reps)==43,'orbits')
    check(set().union(*(orbit(t) for t in reps))==triples,'coverage')
    accepted = FIRST|{A,B,C,D}
    check(accepted<=reps,'representatives')
    for group,expected in [(FIRST,28),({A},6),({B},3),({C,D},8)]:
        check(sum(len(orbit(t)) for t in group)==expected, 'class sizes')
    depths = Counter()
    for t in sorted(reps-accepted):
        level = search(t,'3.39',6)
        depths[level] += 1
        print('Excluded',t,'orbit size',len(orbit(t)),'depth',level)
    print('Excluded',sum(depths.values()),'orbits of',sum(len(orbit(t)) for t in reps-accepted),
          'triples. Depth counts',sorted(depths.items()))
    search(A,'3.155',5,('3.154',RA))
    search(B,'3.2822',6,('3.2821',RB))
    for holes in [C,D]:
        search(holes,'3.303',6,('3.302',RC))


# Witness arithmetic. Coefficients are in ascending degree. Reduce by the
# defining polynomial of the current root, then bound each monomial on a
# rational isolating interval. An ambiguous sign aborts the check.
class Poly:
    modulus = ()
    lo = hi = 0

    def __init__(self, coefficients):
        v = list(map(F,coefficients))
        while len(v) >= len(self.modulus):
            k = len(v)-len(self.modulus)
            a = v[-1]/self.modulus[-1]
            for i,c in enumerate(self.modulus):
                v[k+i] -= a*c
            check(v.pop()==0,'division')
        self.v = v+[F(0)]*(len(self.modulus)-1-len(v))

    @staticmethod
    def of(x):
        return x if isinstance(x,Poly) else Poly([x])

    def __add__(self,other):
        return Poly([x+y for x,y in zip(self.v,self.of(other).v)])
    __radd__ = __add__
    def __neg__(self):
        return Poly([-x for x in self.v])
    def __sub__(self,other):
        return self+(-self.of(other))
    def __rsub__(self,other):
        return -self+other
    def __mul__(self,other):
        p = self.of(other).v
        out = [F(0)]*(len(self.v)+len(p)-1)
        for i,x in enumerate(self.v):
            for j,y in enumerate(p):
                out[i+j] += x*y
        return Poly(out)
    __rmul__ = __mul__
    def __truediv__(self,k):
        return self*F(1,k)
    def sign(self):
        if not any(self.v):
            return 0
        low = sum(x*(self.lo if x>=0 else self.hi)**i for i,x in enumerate(self.v))
        high = sum(x*(self.hi if x>=0 else self.lo)**i for i,x in enumerate(self.v))
        check(low>0 or high<0,('inconclusive interval',self.v))
        return 1 if low>0 else -1

def root(coeff,lower,upper):
    L,U = F(lower),F(upper)
    def value(x):
        return sum(c*x**i for i,c in enumerate(coeff))
    check(0<L<=U and value(L)<=0<=value(U),'root bracket')
    # All defining polynomials are strictly increasing on their brackets.
    check(sum(i*c*(L if c>=0 else U)**(i-1) for i,c in enumerate(coeff) if i)>0,
          'derivative')
    Poly.modulus = tuple(map(F,coeff))
    Poly.lo,Poly.hi = L,U
    return Poly([0,1])

def contains(i,point,w):
    vertices = K[i]
    for (a,b),(c,d) in zip(vertices,vertices[1:]+vertices[:1]):
        x,y = point
        s = (c-a)*(12*y-b*w)-(d-b)*(12*x-a*w)
        if Poly.of(s).sign()<0:
            return False
    return True

def separation(points):
    for (x,y),(u,v) in combinations(points,2):
        a,b = x-u,y-v
        check(Poly.of(a*a+a*b+b*b-1).sign()>=0, 'separation')

def witness(holes,w,sites):
    check(set(sites)==set(K)-set(holes),('labels',holes))
    separation(sites.values())
    for i,point in sites.items():
        check(contains(i,point,w),('membership',i,holes))
    print('Witness',holes,'verified at its defining root')

def witnesses():
    w = root([-3,1],'3','3')
    sites = [(x,y) for x in range(4) for y in range(4-x)]
    separation(sites)
    options = [[i for i in K if contains(i,p,w)] for p in sites]
    observed = set()
    for j in range(len(sites)):
        for labels in product(*(options[:j]+options[j+1:])):
            check(len(set(labels))==9,'lattice label conflict')
            observed.add(tuple(sorted(set(K)-set(labels))))
    check(observed==set().union(*(orbit(t) for t in FIRST)), 'lattice patterns')
    print('Lattice witnesses for all',len(observed),'initial triples verified')
    w = root([8,-12,3],'3.15470053837925','3.15470053837926')
    witness(A,w,{1:(0,0),3:(0,1),4:(w,0),5:(w-1,1),7:(0,w),
                 8:(0,w-1),9:(1,w-1),11:(1,w-2),12:(w/2,0)})
    w = root([-36,57,-37,7],'3.28218333292741','3.28218333292742')
    t = (-7*w*w+31*w-6)/18
    check((2*(2*w-3)*t-(w-2)*(w+3)).sign()==0,'cubic formula')
    check((t-F('1.129')).sign()>0 and (t-F('1.131')).sign()<0,'t bounds')
    witness(B,w,{1:(0,0),3:(0,w-2),4:(w,0),5:(w-1,1),6:(w-1,0),7:(0,w),
                 8:(0,w-1),10:(t,w/2-t+1),12:(t,w/2-t)})
    w = root([-1,-3,1],'3.30277563773199','3.30277563773200')
    h,r = w/2,(w-1)/2
    sites = {1:(0,0),3:(0,1),4:(w,0),6:(w-1,0),7:(0,w),9:(1,w-1),
             10:(h,r),11:(F(1,2),h),12:(r,F(1,2))}
    witness(C,w,sites)
    del sites[11]
    sites[8] = (0,w-1)
    witness(D,w,sites)

if __name__=='__main__':
    finite_checks()
    witnesses()
    print('All finite checks passed. See the paper for the endpoint inequalities.')
