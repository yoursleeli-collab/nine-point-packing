"""An ordered copy of Q(sqrt(13)). All decisions are exact."""
from fractions import Fraction as Q
from dataclasses import dataclass
from functools import total_ordering

def require(ok, what):
    if not ok:
        raise ValueError(str(what))

def coerce(v):
    if isinstance(v, F):
        return v
    if isinstance(v, (Q,int)):
        return F(v)
    raise TypeError(type(v))

@total_ordering
@dataclass(frozen=True,eq=False)
class F:
    a: Q = Q(0)
    b: Q = Q(0)
    def __post_init__(self):
        for name in ('a','b'):
            x=getattr(self,name)
            if not isinstance(x,(Q,int)): raise TypeError(type(x))
            object.__setattr__(self,name,Q(x))
    def sign(self):
        x,y=self.a,self.b
        if x==0: return (y>0)-(y<0)
        if y==0 or x*y>0: return (x>0)-(x<0)
        # Opposite signs. The term of larger magnitude determines the sign.
        d=x*x-13*y*y
        require(d!=0,'irrationality')
        return 1 if x*d>0 else -1
    def __eq__(self,t):
        if not isinstance(t,(F,int,Q)): return False
        t=coerce(t)
        return self.a==t.a and self.b==t.b
    def __lt__(self,t):
        return (self-t).sign()<0
    def __bool__(self):
        return bool(self.a or self.b)
    def __abs__(self):
        return -self if self<0 else self
    def __str__(self):
        if not self.b: return str(self.a)
        return f'({self.a} {"+" if self.b>0 else "-"} {abs(self.b)}*sqrt(13))'
    def __add__(self,t):
        t=coerce(t)
        return F(self.a+t.a,self.b+t.b)
    __radd__=__add__
    def __neg__(self):
        return F(-self.a,-self.b)
    def __sub__(self,t):
        return self+(-coerce(t))
    def __rsub__(self,t):
        return (-self)+t
    def __mul__(self,t):
        t=coerce(t)
        return F(self.a*t.a+13*self.b*t.b,self.a*t.b+self.b*t.a)
    __rmul__=__mul__
    def inverse(self):
        d=self.a*self.a-13*self.b*self.b
        return F(self.a/d,-self.b/d)
    def __truediv__(self,t):
        return self*coerce(t).inverse()
    def __rtruediv__(self,t):
        return coerce(t)*self.inverse()
    def __pow__(self,n):
        if not isinstance(n,int): raise TypeError(type(n))
        if n<0: return self.inverse()**(-n)
        r=F(1)
        for _ in range(n): r=r*self
        return r

g=F(0,1)
c=(3+g)/2
require(c*c==3*c+1 and c>3,'field')
