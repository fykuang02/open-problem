"""Exact cut geometry and finite sweep identities, plus a trapezoid sign test."""
import math
from fractions import Fraction as Q

r = Q(23,25)
# pi>3, sqrt(3)<7/4 and L<41/20
assert Q(41,20)**3 > Q(25,3)
assert 25*3*r**3/6 > Q(25,3)
assert Q(7,4)*Q(41,20)/4+Q(2,100)<r
print('Strong-pair volume and root-grid tests passed for epsilon=1/100.')

n = 5
R = range(n)


def matrix(f):
    return [[f(i,j) for j in R] for i in R]


def mul(a,b):
    return matrix(lambda i,j:sum(a[i][k]*b[k][j] for k in R))


def plus(a,b):
    return matrix(lambda i,j:a[i][j]+b[i][j])


def tr(a):
    return matrix(lambda i,j:a[j][i])


I = matrix(lambda i,j:Q(int(i==j)))
K = I
C = matrix(lambda i,j:Q(0))
for a in R:
    for b in range(a+1,n):
        # A scalar difference contraction, including some inactive pairs.
        z = Q(1) if (a+b)%4==0 else Q(a+1,b+2)
        v = [int(i==a)-int(i==b) for i in R]
        A = plus(I, matrix(lambda i,j:(z-1)*v[i]*v[j]/2))
        noise = matrix(lambda i,j:(1-z*z)*v[i]*v[j]/2)
        K = mul(A,K)
        C = plus(mul(mul(A,C),tr(A)),noise)
        assert plus(C,mul(K,tr(K))) == I
assert K != tr(K) and all(sum(row)==0 for row in C)
print('Nonsymmetric 5-site sweep: 10 exact covariance recursions passed.')

x, p = .37, 1.21
errors = []
for j in range(3,11):
    h = 2.**(-j)
    y = x+h*p
    U,F = math.sin,lambda q:-math.cos(q)
    defect = U(y)-U(x)+h*p*(F(x)+F(y))/2
    incoming = -U(x)-.5*(p-h*F(x)/2)**2 + (h*F(x))**2/8
    reference = -U(y)-.5*(p+h*F(y)/2)**2 + (h*F(y))**2/8
    assert abs(incoming-reference-defect)<1e-14
    assert abs(defect)<=(h*p)**3/12
    errors.append(defect/h**3)
assert abs(errors[-1]-p**3*math.cos(x)/12)<1e-4
print('Scaled defect at h=1/1024: %.7f, cubic limit %.7f' %
      (errors[-1], p**3*math.cos(x)/12))
