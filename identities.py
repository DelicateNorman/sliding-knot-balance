"""Exact algebra for the integral identities and the additional polynomial-speed trefoil."""
import sympy as s
from verify import need
def zero(x):
    entries=list(x) if isinstance(x,s.MatrixBase) else [x]
    for item in entries:
        if s.expand(item)!=0:raise ArithmeticError(item)
def vec(name):
    return s.Matrix(s.symbols(name+'0:3',real=True))

def first_integrals():
    X,Y=vec('x'),vec('y')
    T=s.Matrix([0,0,1])
    a,b,r,k=s.symbols('a b sigma kappa',real=True)
    U=a*X+b*Y
    W=a*Y-b*X
    N=X.cross(Y)
    P=a*a+b*b
    dX=r*b*T
    dY=-r*a*T
    da=-r*(T.dot(Y)+k*b)
    db=r*(T.dot(X)+k*a)
    dP=2*a*da+2*b*db
    dU=da*X+a*dX+db*Y+b*dY
    dN=dX.cross(Y)+X.cross(dY)
    zero(dP+2*r*T.dot(W))
    zero(2*X.dot(dX)+2*Y.dot(dY)-dP)
    zero(dN-r*T.cross(U))
    zero(dU-r*(N.cross(T)+k*W))
    zero(U.cross(W)-P*N)
    zero(U.dot(U)+W.dot(W)-P*(X.dot(X)+Y.dot(Y)))
    zero(U.cross(dU)-r*(k*P+T.dot(U))*N)
    zero(dU.dot(T)+k*dP/2)

def trefoil():
    z,d=s.symbols('z d',real=True)
    I=s.I
    h={0:s.Rational(1,2),1:2*d/5,2:d*d/8,-2:d*d/4}
    w=sum(a*z**(2+3*j) for j,a in h.items())
    v=w.subs(z,1/z)
    def sn(n):return (z**n-z**(-n))/(2*I)
    C=s.Matrix([(w+v)/2,(w-v)/(2*I),2*d*sn(3)/3+d*d*sn(6)/3])
    D=s.expand(I*z*C.diff(z))
    r=1+d*(z**3+z**(-3))+2*d*d
    zero(D.dot(D)-r*r)
    R=s.expand(D.cross(C))
    H=s.Matrix([1,-I,0])
    def coef(X,j):return X.applyfunc(lambda q:s.expand(q).coeff(z,j))
    for f,n,axis in [(D,8,H),(D,6,s.Matrix([0,0,1])),(R,14,H),(R,12,s.Matrix([0,0,1]))]:
        a=coef(f,n)
        if n in (6,12):
            need(s.expand(a[2])!=0)
            need(len(s.Poly(a[2],d,extension=I).terms())==1)
        else:
            need(s.expand(a[0])!=0)
            need(len(s.Poly(a[0],d,extension=I).terms())==1)
            zero(a-a[0]*axis)
    for f,dx,dz in [(D,8,6),(R,14,12)]:
        for j in range(dx+1,17):zero(coef(f,j))
        for j in range(dz+1,17):zero(coef(f,j)[2])
    rest=sum(2*(j-k)**2*h[j]*h[k] for j in h for k in h if j>k and (j,k)!=(1,0))
    zero(rest-3*d*d/2-19*d**3/10-d**4)
    need(rest.subs(d,s.Rational(1,10))<s.Rational(2,100))
if __name__=="__main__":
    first_integrals()
    trefoil()
    print("first integrals and polynomial-speed trefoil identities passed")
