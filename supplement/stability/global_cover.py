"""Direct coarse localization for the three-medial case only. Python 3 standard library.
A cell is a product of three closed length-1 intervals cut by sum=N.
The deletion test bounds each of the three differences independently.
Uses no corner moves, assumed contacts, orbit reduction or manuscript code.
"""
from itertools import combinations, product
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache

W = F(3303,1000)

def require(test, info):
    if not test:
        raise ArithmeticError(str(info))

# Barycentric order x,y,z. (half index, nearest local vertex index)
# Index 3 means the reversed half in the middle.
KEY = {1:(2,2),2:(2,0),3:(2,1),4:(0,0),5:(0,1),6:(0,2),
       7:(1,1),8:(1,2),9:(1,0),10:(3,2),11:(3,0),12:(3,1)}

def root(i):
    k,j = KEY[i]
    return tuple(int(d==k) for d in range(3))  # for N=2

@lru_cache(None)
def children(i,cell,N):
    # Refine a cell at N to cells at 2N. At the new scale N is the half-side.
    k,j = KEY[i]
    result=[]
    for b in product((0,1),repeat=3):
        p=tuple(2*t+q for t,q in zip(cell,b))
        if 2*N-sum(p) not in (1,2):
            continue
        # Lower ends of local weights. Discard only a strict failure.
        m=tuple((N-1-t if k==3 else t-N*int(d==k)) for d,t in enumerate(p))
        if m[j]+1 >= max(m):
            result.append(p)
    return result

def support(a,domain,threshold):
    x,y,z=a
    for X,Y,Z in domain:
        if (abs(x-X)+1)**2+(abs(y-Y)+1)**2+(abs(z-Z)+1)**2>=threshold:
            return True
    return False

def propagate(cells,N):
    threshold=-((-2*N*N*W.denominator**2)//W.numerator**2)
    changes=set(cells)
    while changes:
        j=min(changes)
        changes.remove(j)
        for i in cells:
            if i==j:
                continue
            pts=[a for a in cells[i] if support(a,cells[j],threshold)]
            if not pts:
                return False
            if len(pts)<len(cells[i]):
                cells[i]=pts
                changes.add(i)
    return True

def matches(holes):
    # t=1/c=c-3 satisfies t^2+3t-1=0. Two rational endpoint evaluations suffice.
    left,right=F(3027756,10**7),F(3027757,10**7)
    require(left*left+3*left<1<right*right+3*right,'t bracket')
    expected={}
    for t in (left,right):
        reps={1:(0,0,1),4:(1,0,0),7:(0,1,0),
              3:(0,t,1-t),6:(1-t,0,t),9:(t,1-t,0),
              10:(F(1,2),(1-t)/2,t/2),11:(t/2,F(1,2),(1-t)/2),
              12:((1-t)/2,t/2,F(1,2))}
        if holes==(3,6,9):
            perm=[1,0,2,3]
            inv={v:i for i,v in KEY.items()}
            reps={inv[perm[KEY[i][0]],perm[KEY[i][1]]]:(y,x,z) for i,(x,y,z) in reps.items()}
        require(set(reps)==set(KEY)-set(holes),('labels',holes))
        for i,r in reps.items():
            expected.setdefault(i,[]).append(r)
    return expected

def radius(holes,cells,N):
    expected=matches(holes)
    result={}
    for i,D in cells.items():
        ends=[(F(min(p[d] for p in D),N),F(1+max(p[d] for p in D),N)) for d in range(3)]
        result[i]=W*max(abs(r[d]-s) for r in expected[i] for d in range(3) for s in ends[d])
    return result

def main():
    survivors={}
    hist=Counter()
    for holes in combinations(range(1,10),3):
        cells={i:[root(i)] for i in KEY if i not in holes}
        N=2
        while N<8192:
            cells={i:[q for a in domain for q in children(i,a,N)] for i,domain in cells.items()}
            N*=2
            require(all(cells.values()),'empty after subdivision')
            if not propagate(cells,N):
                hist[N]+=1
                print('Eliminated',holes,'at',N)
                break
            if holes in ((2,5,8),(3,6,9)) and N>=64:
                bounds=radius(holes,cells,N)
                if max(bounds.values())<F(1,25):
                    survivors[holes]=N,bounds
                    break
        else:
            raise ArithmeticError(('unresolved',holes,N))
    require(set(survivors)=={(2,5,8),(3,6,9)} and sum(hist.values())==82,'case count')
    print('Eliminated by scale',sorted(hist.items()))
    for holes,(N,bounds) in survivors.items():
        print('Matched',holes,'N',N,'maximum bound',max(bounds.values()))
        for i in sorted(bounds):
            print('  label',i,'distance <=',bounds[i])
    print('PASS all 84 choices, R < 1/25, medial indices preserved.')
if __name__=='__main__':
    main()
