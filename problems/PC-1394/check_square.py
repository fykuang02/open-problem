"""Check the four-line response and its integrated coefficient.

Run with Python 3 and NumPy via python check_square.py. K2 is applied as
a complex matrix in ordinary spatial order. All initial and final colors
are enumerated. The finite momentum law is an independent normalization
test. The continuum quadratures at the end are numerical diagnostics only.
"""

from itertools import combinations, permutations, product
from math import pi
import numpy as np


MIX = np.array([0., .17, .61, .93, 1.])  # q = 1-alpha, including both endpoints
TOL = 3.e-12
MAX_ERROR = {}


def check(name, actual, predicted):
    err = float(np.max(np.abs(np.asarray(actual) - np.asarray(predicted))))
    if not np.isfinite(err) or err > TOL:
        raise ArithmeticError((name, err, actual, predicted))
    MAX_ERROR[name] = max(MAX_ERROR.get(name, 0.), err)


def prefactor(q):
    return q * ((1-q)/2 + q)**2


def cross_coefficients(k):
    eta = .5 / np.tan(k/2)
    h = eta[None, :] - eta[:, None]
    return h / (1+h*h)


class SpinSpace:
    def __init__(self, m, colors=3):
        self.m = m
        states = np.array(list(product(range(colors), repeat=m)))
        self.identity = np.eye(len(states), dtype=complex)
        self.spin = np.array([.5, -.5, 0.])[states]
        self.swap = []
        for a in range(m-1):
            b = a + 1
            dest = states.copy()
            dest[:, [a,b]] = states[:, [b,a]]
            index = np.ravel_multi_index(dest.T, (colors,)*m)
            sign = np.where((states[:,a] < 2) & (states[:,b] < 2), -1, 1)
            self.swap.append((index, sign[:, None]))
        condit, weight = [], []
        for q in (MIX if colors == 3 else [0.]):
            probs = np.array([(1-q)/2, (1-q)/2, q])[states]
            # Conditional probability of every other color times sign of mark.
            marked = 2 * self.spin.copy()
            for i in range(m):
                marked[:,i] *= np.prod(np.delete(probs, i, axis=1), axis=1)
            condit.append(marked.T)
            if q < 1:
                weight.append(self.spin.T * np.prod(probs, axis=1) * (4/(1-q)))
        self.conditional, self.weighted = np.array(condit), np.array(weight)

    def evolve(self, k, word):
        # word lists adjacent spatial swaps by the position of the left slot.
        U = self.identity
        labels = list(range(self.m))
        for slot in word:
            i,j = labels[slot:slot+2]
            z, w = np.exp(1j*k[[i,j]])
            ratio = (1+z*w-2*w)/(1+z*w-2*z)
            dest, sign = self.swap[slot]
            # Direct K2, with no rapidity representation or partial tracing.
            U = -.5*((1+ratio)*U + (ratio-1)*sign*U[dest])
            labels[slot], labels[slot+1] = j,i
        return U, tuple(labels)

    def response(self, U):
        final_spin = (np.abs(U)**2).T @ self.spin
        return self.conditional @ final_spin, self.weighted @ final_spin


def crossing_word(X, v):
    # Extract the actual crossing order by solving the trajectory equations.
    meetings = []
    for i,j in combinations(range(len(X)), 2):
        if X[i]+v[i] > X[j]+v[j]:
            meetings.append(((X[j]-X[i])/(v[i]-v[j]), i, j))
    labels, word = list(range(len(X))), []
    last = 0.
    for t,i,j in sorted(meetings):
        slot = labels.index(i)
        if not (last < t < 1 and labels[slot+1] == j):
            raise ValueError("nongeneric test geometry")
        word.append(slot)
        labels[slot:slot+2] = [j,i]
        last = t
    return word


def alternate_word(order):
    # Realize the same permutation by bringing each requested label to the front.
    labels, word = list(range(len(order))), []
    for pos, label in enumerate(order):
        i = labels.index(label)
        while i > pos:
            word.append(i-1)
            labels[i-1], labels[i] = labels[i], labels[i-1]
            i -= 1
    return word


def check_permutations(m):
    X = np.array([-.704, -.237, .169, .793])[:m]
    Y = np.array([-.859, -.311, .041, .673])[:m]
    space = SpinSpace(m)
    two = SpinSpace(m, colors=2)
    count = full = 0
    for order in permutations(range(m)):
        v = Y[np.argsort(order)]-X
        if len(set(np.round(v, 9))) != m:
            raise ValueError("coincident velocities")
        word = crossing_word(X, v)
        square = (m == 4 and set(order[:2]) == {2,3})
        full += int(square)
        angle = np.arcsin(-v/2)
        for second in product([False, True], repeat=m):
            k = np.where(second, pi-angle, angle)
            U, final = space.evolve(k, word)
            if final != order:
                raise ValueError((order, final))
            V, _ = space.evolve(k, alternate_word(order))
            check("K2 braid amplitudes", U, V)
            M, trace = space.response(U)
            U2, _ = two.evolve(k, word)
            M2, _ = two.response(U2)
            check("q=0 two-color reduction", M[0], M2[0])
            check("F2 conditional vs weighted", M[:-1], trace)
            check("F2 sums", M.sum(axis=1), 1.)
            check("F2 sums", M.sum(axis=2), 1.)
            diff = M - M[0]
            cuts = diff.cumsum(axis=1).cumsum(axis=2)
            target = np.zeros_like(cuts)
            if square:
                c = cross_coefficients(k)
                target[:,1,1] = -2*prefactor(MIX)*np.prod(c[:2,2:])
            check("F3 all cuts", cuts, target)
            marked = np.sum(diff*(Y[None,:]-X[:,None])**2, axis=(1,2))
            by_cuts = -2*np.einsum("i,j,qij->q", np.diff(X), np.diff(Y),
                                    target[:,:-1,:-1])
            check("F4 marked displacement", marked, by_cuts)
            count += 1
    print("m=%d   final permutations=%d   full block exchanges=%d"
          "   branch-resolved tests=%d" %
          (m, count//(2**m), full, count))


ROOT, WEIGHT = np.polynomial.legendre.leggauss(3)


def ordered_area(long, other):
    # Area of 0 < y < other, y < x < long.
    low = np.minimum(long, other)
    return low*(long-low/2)


def ordered_cut_volume(v):
    # Do not permute or average within either block. The ordered areas
    # multiply to a quartic polynomial on the common xi interval.
    left, right = max(v[2:]), min(v[:2])
    if left >= right:
        return 0.
    xi = (left+right)/2 + (right-left)*ROOT/2
    L = ordered_area(v[0]-xi, v[1]-xi)
    R = ordered_area(xi-v[3], xi-v[2])
    return (right-left)/2 * np.dot(WEIGHT, L*R)


def square_integral(k, mass):
    # F5. On each velocity interval the integrand is a quartic.
    v = -2*np.sin(k)
    c = cross_coefficients(k)
    knots = np.unique(np.r_[v, -2., 2.])
    total = 0.
    for lo, hi in zip(knots[:-1], knots[1:]):
        for x, weight in zip(ROOT, WEIGHT):
            xi = (lo+hi+(hi-lo)*x)/2
            up = mass*np.maximum(v-xi, 0.)
            down = mass*np.maximum(xi-v, 0.)
            inner = (c*down) @ c.T
            total += (hi-lo)*weight/2 * (up @ (inner**2) @ up)
    return total


def integrated_test():
    # This is a discrete momentum law, with nonuniform probabilities.
    # The normalized Poisson counting measures and cut volumes are unchanged.
    k = np.array([-2.93, -2.28, -1.04, -.38, .42, 1.21, 2.14, 2.81])
    mass = np.array([1., 3., 2., 4., 3., 1., 2., 5.])
    mass /= mass.sum()
    v = -2*np.sin(k)
    space = SpinSpace(4)
    coeff = np.zeros_like(MIX)
    count = 0
    for labels in product(range(len(k)), repeat=4):
        ind = np.array(labels)
        volume = ordered_cut_volume(v[ind])
        if volume == 0:
            continue
        # Internal block permutations leave the two cuts fixed.
        U, _ = space.evolve(k[ind], (1, 0, 2, 1))
        response, _ = space.response(U)
        cut = response[:,:2,:2].sum(axis=(1,2))
        coeff += -2*(cut-cut[0])*volume*np.prod(mass[ind])
        count += 1

    I = square_integral(k, mass)
    predicted = prefactor(MIX)*I
    if I <= 0:
        raise ArithmeticError("expected positive square integral")
    check("F1 vs F5 integrated", coeff, predicted)
    print("Finite momentum law   nonzero ordered quartets=%d   I=%.12g" %
          (count, I))
    print("  q      ordered K2 + cuts      F1 + F5")
    for q, direct, theory in zip(MIX, coeff, predicted):
        print("  %.2f    %.12f     %.12f" % (q, direct, theory))


if __name__ == "__main__":
    print("All momentum branches, q =", MIX.tolist())
    for m in (2,3,4):
        check_permutations(m)
    integrated_test()
    for key in sorted(MAX_ERROR):
        print("%-29s  max error below %.0e" % (key, TOL))
    print("Continuum F5 diagnostics with a uniform midpoint momentum mesh")
    for size in (32,64,128):
        momentum = (np.arange(size)+.5)*2*pi/size-pi
        print("  N=%3d   I=%.10f" %
              (size, square_integral(momentum, np.full(size, 1./size))))
