"""Exact local algebra checks for PC-91148, not an existence computation."""
from fractions import Fraction as Q
from math import comb
from random import Random

rng = Random(91148)


def draw():
    return Q(rng.randint(-21, 21), rng.randint(1, 23))


def force(u):
    return u + u*u


def potential(u):
    return u*u/2 + u**3/3


def test_local():
    A, B, Bm, Ap, P, Pp, L = [draw() for _ in range(7)]
    m = Q(rng.randint(1, 50), 51)
    c2 = 3 + abs(draw())
    R, D = A+B, A-B
    U, V = R/2+(R*R+D*D)/4, (1+R)*D/2
    assert U+V == force(A) and U-V == force(B)
    assert potential(A)+potential(B) == R**2/4+R**3/12+(1+R)*D**2/4
    P1 = (force(A)-force(Bm))/c2
    L1 = (force(B)-force(A))/(m*c2)
    Pp1 = (force(Ap)-force(B))/c2
    A1, B1 = L-P, Pp-L
    A2 = (force(B)/m - (1+1/m)*force(A) + force(Bm))/c2
    B2 = (force(Ap) - (1+1/m)*force(B) + force(A)/m)/c2
    assert A2 == L1-P1 and B2 == Pp1-L1
    delta2 = m*c2/2
    assert delta2*(A2-B2)+(1+R)*D == -delta2*(P1+Pp1)
    denergy = c2*(P*P1+m*L*L1) + force(A)*A1 + force(B)*B1
    assert denergy == Pp*force(B)-P*force(Bm)
    # Integrating twice gives the heavy-separation identity.
    Rm, Rp, Dm, Dp = [draw() for _ in range(4)]
    integral_L = (Dp-D+R+Rp)/2
    integral_Lm = (D-Dm+Rm+R)/2
    assert (integral_L + integral_Lm)/2 == (Dp-Dm+Rm+2*R+Rp)/4


def test_oscillator(k):
    # Jets at one point, respecting the order-k oscillator identity.
    a, z = [[draw() for _ in range(k+2)] for _ in range(2)]
    a[0] = 1+abs(a[0])
    d2 = Q(1, 23)
    g, gp = draw(), draw()
    h = d2*g - sum(comb(k,j)*a[j]*z[k-j] for j in range(1,k+1))
    hp = d2*gp - sum(comb(k,j)*(a[j+1]*z[k-j] + a[j]*z[k+1-j])
                     for j in range(1,k+1))
    rem = d2*gp - sum(comb(k,j)*a[j+1]*z[k-j] for j in range(1,k+1))
    rem -= sum(comb(k,j)*a[j]*z[k+1-j] for j in range(2,k+1))
    assert hp == -k*a[1]*z[k] + rem
    y = z[k]-h/a[0]
    yp = z[k+1]-hp/a[0]+h*a[1]/a[0]**2
    zpp = (h-a[0]*z[k])/d2
    energy_prime = 2*d2*z[k+1]*zpp + a[1]*y*y + 2*a[0]*y*yp
    assert energy_prime == (2*k+1)*a[1]*y*y - 2*y*rem + 2*(k+1)*y*h*a[1]/a[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    for _ in range(128):
        test_local()
    print("128 rational tests passed: force, potential, oscillator, flux and shift signs.")
    for k in range(11):
        for _ in range(16):
            test_oscillator(k)
    print("176 rational jet tests passed for orders 0 through 10.")
    print("No root finding, profile existence or tail cancellation is inferred.")
