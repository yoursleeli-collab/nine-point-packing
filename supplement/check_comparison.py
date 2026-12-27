"""Independent rational endpoint checks for sections 4.1 and 8, Lemma 8.1.
These are supporting calculations. The monotonicity arguments are in the paper.
"""
from fractions import Fraction as F
from check import RA, RB, RC

def require(b, name):
    if not b:
        raise ValueError(name)

def main():
    # Each row gives R and P, with axes chosen to send the corner to (w,0).
    pairs=[(RA,8,11,1,0),(RA,9,11,1,2),(RB,6,12,0,1),
           (RB,5,10,0,2),(RC,6,12,0,1),(RC,9,10,1,2)]
    for rows,i,j,p,q in pairs:
        data={(a,b):(lo,hi) for a,b,lo,hi in rows}
        for key,m,M in [((i,p),210,232),((i,q),0,4),((j,p),109,120),((j,q),46,106)]:
            lo,hi=data[key]
            require(m<=lo<=hi<=M,('comparison box',key))
    a0=F('3.154')
    W=F('3.303')
    require(3*(a0-2)**2<4,'lower bound for a')
    require(a0-1-F('.4')*F('.04')>=F('2.138') and W-1<=F('2.303'),'comparison path')
    require(2*(F('2.10')-F('1.20'))-F('1.06')>=F('.74'),'increasing direction')
    require(F('.2')*(F('2.32')-F('1.09'))+F('1.6')*(F('.04')-F('.46'))<=F('-.426'),'return direction')
    print('PASS all six comparison frames, full path up to 3.303 and both derivative margins')
    L=F('3.302')
    eta=(W*W-3*W-1)/4
    require(L*L-3*L-1<0<eta<F('.00021') and (2*W-3)/4<F('.902'),'eta')
    r=(W-1)/2
    require(2*(F('1.18')-L+1)+F('.56')<0,'first quadratic')
    require(L/2-1+2*F('.48')>1,'v slope')
    require(2*F('.62')+F('1.14')-W+1>0,'H_x')
    require(-2<F('.62')+2*(F('1.14')-W+1) and F('.66')+2*(F('1.18')-L+1)<-1,'H_y')
    require(2*F('.56')-(L-1)/2<0 and 3*r-F('.5')+3*eta<3,'quadratic upper bound')
    require(F('.7')*12>=5 and F('.42')*12>=5,'outer sites')
    require(W**2<12*F('.955')**2 and 12*eta<1,'corner radius')
    require(24*eta < (1-F('.955'))*F('.12') and 24<28*(1-F('.12')),'corner recovery')
    require(28*F('.902')+1/L<26,'chosen matching')
    print('PASS Lemma 8.1 scalar bounds and chosen matching constant 26')

if __name__=='__main__':
    main()
