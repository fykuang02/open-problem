"""Compare the finite pinning expansion to a determinantal Gram calculation at beta=2."""
import mpmath as mp
mp.mp.dps = 54
pi = mp.pi
gamma = mp.gamma

def check(n, b):
    b = mp.mpf(b)
    m, r, beta = n-1, 2, 2
    g = mp.mpf(r+beta)
    h = beta/g
    def moment(ell):
        return mp.sinh(pi*b)/(pi*(b+1j*ell)) if b else int(ell == 0)
    def gram(j,k):
        d = k-j
        return 2*moment(d)-moment(d+1)-moment(d-1)
    G = mp.matrix([[gram(j,k) for k in range(n)] for j in range(n)])
    inverse = G**(-1)
    EY = m*(g+beta*m/2)*(1+4*b*b/g**2)/((g-1)*(1+beta/(2*g)))
    prediction = -h*(1-h)*g*EY/(8*n*n)
    observed = []
    for sigma in [-1,1]:
        x = sigma*mp.mpf("1e-6")
        theta = x/n
        vec = mp.matrix([[mp.exp(1j*j*theta) for j in range(n)]])
        weight = (2*mp.sin(theta/2))**r*mp.exp(b*(theta-sigma*pi))
        exact = weight*(vec*inverse*vec.H)[0].real/(2*pi*n)
        K = abs(gamma(2+1j*b))**2*mp.exp(-sigma*pi*b)/(2*pi*gamma(3)*gamma(4))
        prefactor = K*abs(x)**r*gamma(1+r+n)/(n**r*gamma(1+n))
        prefactor *= mp.sinc(theta/2)**r*mp.exp(b*(1+h*m)*x/n)
        observed.append((exact/prefactor-1)/x**2)
    print("n", n, "b", float(b), "prediction", mp.nstr(prediction,11),
          "left/right", *[mp.nstr(a,11) for a in observed])
    assert max(abs(a-prediction) for a in observed) < mp.mpf("1e-7")

for n in (5,12):
    for b in ("0",".4","-.3"):
        check(n,b)
