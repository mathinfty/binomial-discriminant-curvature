"""Independent enclosure of the two higher position polynomials.

Python 3.10+ and python-flint 0.9.0. The input interval for the critical
saddle is the one certified in certificate.py. This script independently
computes local series, uses a third-step shifted grid of length 2048, inverts
the local Legendre map by the Lagrange formula, then solves stationarity
in the coefficient coordinate. All numerical checks use Arb balls.
"""

from math import comb, factorial
from flint import arb, acb, arb_series, acb_series, ctx

ctx.prec=216
ctx.cap=12
A=arb
B=acb
BX=acb_series
AT=arb_series
M=2048
O=9


def require(c):
    if not c:
        raise ValueError("enclosure failed")


def domain():
    # Work on |u-5.1| <= .02, |Im x| <= .08.
    require((A(".08")-A("2.55")*A(".6")+A(".017")).exp() < A(".24"))
    require(A("2.56")*A(".6")/(A("1.53")-A(".097")).sinh() < A(".8"))
    # Explicit upper bounds for the four strip integrands.
    f=A("1.7")
    p,D,L=A(4),A(5),A(26)
    h3,h4,h5,h6=2,5,20,90
    C2=h4*L**2/8+5*h3**2*L**3/24
    C3=h6*L**3/48+(35*h4**2*L**4/384+7*h3*h5*L**4/48)
    C3+=35*h3*h3*h4*L**5/64+385*h3**4*L**6/1152+C2*C2/2
    D1=p*f*L*D/4
    D2=D*((2*h5*L**2+p*h4*L**3*f)/8
          +5*(4*h3*h4*L**3+3*p*f*h3*h3*L**4/2)/24)
    require(C2<2*10**4 and C3<3*10**9 and D1<300 and D2<10**8)
    bound=2*f*C3+D1*C2+D2*5+D1*D1/A("1.2")
    require(bound<10**15)
    err=2*10**15/((A(M)*A(".08")).exp()-1)
    require(err*factorial(8)*10**16<A("1e-34"))
    print("Quadrature derivative error <=",err*factorial(8)*10**16)


def center(u,z):
    # Newton only proposes a center. The disk is checked independently.
    f=B(1)
    for _ in range(12):
        w=z*(-u.mid()*f/2).exp()
        den=1-w+u.mid()*w*(1+f)/2
        f=(f-(f-1-w*(f+1))/den).mid()
    w=z*(-u*f/2).exp()
    require(abs(f-(1+w)/(1-w))<A("1e-23"))
    eps=A("0 +/- 1e-22")
    F=f+B(eps,eps)
    w=z*(-u*F/2).exp()
    require(F.real>A(".6") and abs(F)<A("1.7"))
    require(abs(u*w/(1-w)**2)<A(".8"))
    return F


def local(u,z):
    U=BX([u,1],O)
    val=[center(u,z)]
    # Extract coefficients of F-1-z*(F+1)*exp(-uF/2)=0 directly.
    f=val[0]
    den=1+z*(-u*f/2).exp()*(u*(1+f)/2-1)
    for k in range(1,O):
        f=BX(val,O)
        err=f-1-z*(f+1)*(-U*f/2).exp()
        val.append(-err[k]/den)
    f=BX(val,O)
    p=f*f-1
    D=1+U*p/4
    L=U/D
    def re(Y):
        return AT([Y[j].real for j in range(O)],O)

    a=re(f)
    require(a[0]>A(".6") and D[0].real>0)

    # Differentiate the Riccati identity F_y=(1-F^2)/2.
    deriv=[f,-p/2]
    for m in range(1,5):
        deriv.append(-sum(comb(m,j)*deriv[j]*deriv[m-j] for j in range(m+1))/2)
    h={m:deriv[m-1]/2 for m in range(3,7)}
    # Direct partition enumeration of the Gaussian saddle integral.
    e1,e2,d_e1=BX([],O),BX([],O),BX([],O)
    for counts in [(2,0,0,0),(0,1,0,0),
                   (4,0,0,0),(2,1,0,0),(0,2,0,0),(1,0,1,0),(0,0,0,1)]:
        order=sum((j-2)*v for j,v in enumerate(counts,3))
        k=sum(j*v for j,v in enumerate(counts,3))//2
        p0=L**k*(factorial(2*k)//(2**k*factorial(k)))
        p1=k*L**(k-1)*(p*f*L**2/(2*D))*(factorial(2*k)//(2**k*factorial(k)))
        for j,v in enumerate(counts,3):
            p0,p1=p0/factorial(v),p1/factorial(v)
            for _ in range(v):
                if order==2:
                    p1=(p1*h[j]+p0*2*h[j+1]/D)/factorial(j)
                p0=p0*h[j]/factorial(j)
        if order==2:
            e1+=p0
            d_e1+=p1
        else:
            e2+=p0
    b1=-re(D.log())/2
    b2=re(e1)
    b3=re(e2-e1**2/2)
    a1=re(U*f*p/(4*D**2))
    a2=re(d_e1)
    # The integrated pairing <A_1 Re b_2> equals <A_2 Re b_1>
    # by orthogonality of the Fourier modes.
    return (a**3/6, a*a.log()+2*a*b1, 2*a*b2+a1*(1+a.log()+b1),
            2*a*b3+a2*(1+a.log()+2*b1)+a1**2/(2*a))


def mvals(u):
    sums=[AT([],O) for _ in range(4)]
    for j in range(M):
        z=B(0,2*A.pi()*(3*j+1)/(3*M)).exp()
        for k,g in enumerate(local(u,z)):
            sums[k]+=g
    err=AT([A("0 +/- 1e-34") for j in range(O)],O)
    J,B1,B2,B3=[row/M+err for row in sums]
    U=AT([u,1],O)
    return (J-1/(2*U),B1.derivative()+1/(2*U)-A(1)/4,
            B2.derivative()+A(1)/12-U/24,B3.derivative()+U/24)

def prod(x,y):
    return [sum(x[j]*y[k-j] for j in range(k+1)) for k in range(min(len(x),len(y)))]


def diff(x,k=1):
    return [v*(factorial(j)//factorial(j-k)) for j,v in enumerate(x) if j>=k]


def inv(x):
    b=[1/x[0]]
    for k in range(1,len(x)):
        b.append(-b[0]*sum(x[i]*b[k-i] for i in range(1,k+1)))
    return b


def inverse_derivative(m):
    # w=H'_n(u*+h)-H'_n(u*), X(h)=w/h. Then
    # [w^k] dh/dw = [h^k] X(h)^(-k-1) by Lagrange inversion.
    def coeff(k):
        return AT([g[k] if k<g.prec else A(0) for g in m],4)
    K=inv([coeff(k) for k in range(1,9)])
    J=[]
    power=K
    for k in range(8):
        J.append(power[k])
        power=prod(power,K)
    return coeff(0),J


def positions(m):
    x0,J=inverse_derivative(m)
    v=inv(J)
    Axx=diff(prod(J,diff(v)))
    C=prod(v,Axx)
    a=[c/12 for c in C]
    b=[-x/12-y/96 for x,y in zip(prod(v,diff(a,2)),prod(C,C))]
    # Four terms in the derivative of the scaled objective, in w.
    grad=[diff(J),[x/2 for x in diff(Axx)],[-x for x in diff(a,3)],
          [-x for x in diff(b,3)]]
    t=AT([0,1],4)
    def at(rho):
        s=t*rho
        c=[sum(grad[i][j]*s**i for i in range(4-j)) for j in range(4)]
        c[0]-=t**2*s*diff(prod(J,J))[0]/2
        require(c[0][0].contains(0) and c[1][0]>0)
        y1=-c[0][1]/c[1][0]
        y2=-(c[0][2]+c[1][1]*y1+c[2][0]*y1*y1)/c[1][0]
        y3=-(c[0][3]+c[1][1]*y2+c[1][2]*y1+
             c[2][0]*2*y1*y2+c[2][1]*y1**2+c[3][0]*y1**3)/c[1][0]
        return x0+AT([0,y1,y2,y3],4)
    d={j:at(j) for j in range(-2,3)}
    a0=d[0]
    odd1=(d[1]-d[-1])/2
    even=(d[1]+d[-1])/2-d[0]
    cubic=(d[2]-d[-2]-4*odd1)/12
    coeffs=(a0,odd1-cubic,even,cubic)
    for i in range(4):
        for j in range(i):
            require(coeffs[i][j].contains(0))
    return [[v[k] for v in coeffs[:k+1]] for k in range(4)]


def main():
    domain()
    u=A("5.108065386099368625528745 +/- 5.1e-24")
    require(u.contains(A("5.10806538609936862552874")))
    require(u.contains(A("5.10806538609936862552875")))
    m=mvals(u)
    require(m[0][2].contains(0))
    v=m[0][1]
    d2=6*m[0][3]
    d3=24*m[0][4]
    c1=-m[1][1]/v**2
    c2=d2/(2*v**3)
    print("C1",c1,c2)
    require(A("290.48120263")<c1<A("290.48120264"))
    require(A("-1033.398430")<c2<A("-1033.398429"))
    rows=positions(m)
    for k,row in enumerate(rows):
        print("X",k,row)
    require(A("-0.027579960")<rows[1][0]<A("-0.027579959"))
    require(A("-0.686254300")<rows[1][1]<A("-0.686254299"))
    require((rows[1][1]-d3/(2*d2)).contains(0))
    ref=[["0.220945999","-1.855763071","-12.855448274"],
         ["14.261356357","-194.282930433","82.355807688","48.349195735"]]
    for row,expected in zip(rows[2:],ref):
        for x,y in zip(row,expected):
            require(abs(x-A(y))<A("1e-7"))
    print("Independent shifted-grid, Lagrange and stationary checks passed.")


if __name__=="__main__":
    main()

