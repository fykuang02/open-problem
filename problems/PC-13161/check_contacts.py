"""Exact finite checks of the two-region contact and conditional arm arguments.

Run python -I -B -OO check_contacts.py. Standard library only. Work at
exp(2 beta) = 2 so each copy has edge weights 2 and 1. The open probability
on an eligible edge is 3/4. All probabilities are enumerated or summed by
exact conditional independence. Natural logs use integer enclosures.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

P = F(3, 4)
SCALE = 10**24


class Failed(ArithmeticError):
    pass


def check(ok, reason):
    if not ok:
        raise Failed(reason)


def reject(action, reason):
    try:
        action()
    except Failed:
        return
    raise Failed("negative control survived " + reason)


def atanh_bounds(x):
    """Enclose log((1+x)/(1-x)) by a positive series and its geometric tail."""
    check(0 <= x <= F(1, 3), "bad scaled logarithm")
    lo = sum(2*x**j/j for j in range(1, 60, 2))
    hi = lo + 2*x**61/(61*(1-x*x))
    return lo, hi


LOG2 = atanh_bounds(F(1, 3))


@lru_cache(maxsize=None)
def ilog(n):
    check(type(n) is int and n > 0, "logarithm of nonpositive weight")
    j = n.bit_length() - 1
    a = 1 << j
    lo, hi = atanh_bounds(F(n-a, n+a))
    lo = (lo + j*LOG2[0])*SCALE
    hi = (hi + j*LOG2[1])*SCALE
    return lo//1, -((-hi)//1)


def log_ratio(n, d):
    a, b = ilog(n)
    c, e = ilog(d)
    return a-e, b-c


def metric(x, y):
    return sum(abs(a-b) for a, b in zip(x, y))


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length()-1
        mask ^= b


def swap(s, sites):
    return tuple(3-v if i in sites else v for i, v in enumerate(s))


def eligible(a, b):
    # 1 is X positive, Y negative. 2 is the reverse. 0 and 3 are agreements.
    return a == b and a in (1, 2)


def spin_weight(a, b):
    return 1 << (2-(a ^ b).bit_count())


class Motif:
    """The first two vertices form Lambda. Every remaining vertex in Delta
    lies on its inner boundary. Outside Delta only fixed spins are needed.
    """

    def __init__(self, vertices, outside):
        self.n = n = len(vertices)
        self.core = {0, 1}
        self.rim = set(range(2, n))
        self.edges = [(i, j) for i in range(n) for j in range(i+1, n)
                      if metric(vertices[i], vertices[j]) == 1]
        self.cross = sum(1 << e for e, (i, j) in enumerate(self.edges)
                         if i < 2 <= j)
        self.adj = [[] for _ in range(n)]
        for e, (i, j) in enumerate(self.edges):
            self.adj[i].append((1 << e, j))
            self.adj[j].append((1 << e, i))
        self.ext = [(i, j) for i, x in enumerate(vertices)
                    for j, y in enumerate(outside) if metric(x, y) == 1]
        check(self.edges[0] == (0, 1), "missing interior edge")
        check({i for i, j in self.ext} == self.rim, "wrong inner boundary")
        self.cost = {i for e in bits(self.cross) for i in self.edges[e]}
        check(self.cost == set(range(n)), "unexpected crossing coverage")

    def reference(self, pinned_rim, outside):
        law = {}
        free = self.n - len(pinned_rim)
        check(free in (2, self.n), "bad fibre")
        for vals in product(range(4), repeat=free):
            s = vals + pinned_rim
            base = 1
            for i, j in self.ext:
                base *= spin_weight(s[i], outside[j])
            mask = 0
            for e, (i, j) in enumerate(self.edges):
                if eligible(s[i], s[j]):
                    mask |= 1 << e
                else:
                    base *= spin_weight(s[i], s[j])
            flags = mask
            while True:
                law[s, flags] = base * 3**flags.bit_count()
                if not flags:
                    break
                flags = (flags-1) & mask
        return law

    def components(self, s, flags):
        """Classify using full original components independently of the decoder."""
        left = {i for i, a in enumerate(s) if a in (1, 2)}
        neg, pos, free = set(), set(), []
        while left:
            root = min(left)
            cluster = {root}
            pending = [root]
            left.remove(root)
            while pending:
                i = pending.pop()
                for b, j in self.adj[i]:
                    if flags & b and j in left:
                        check(s[j] == s[root], "inconsistent open cluster")
                        cluster.add(j)
                        pending.append(j)
                        left.remove(j)
            if cluster & self.rim:
                (neg if s[root] == 2 else pos).update(cluster)
            else:
                free.append(cluster)
        return neg, pos, free

    def transform(self, s, flags, neg):
        changed = neg & self.core
        closing = 0
        for i in changed:
            for b, j in self.adj[i]:
                if b & self.cross:
                    closing |= b
        return swap(s, changed), flags & ~closing

    def explore(self, image, original=None, code=None):
        """Encode or decode. In decoding mode the only inputs are image and code."""
        check((original is None) != (code is None), "use exactly one mode")
        spins, known = image
        starts = sorted(i for i in self.rim if spins[i] == 2)
        queue, found = deque(starts), set(starts)
        used, record = 0, []
        while queue:
            i = queue.popleft()
            for b, j in self.adj[i]:
                if b & self.cross and not b & used:
                    if original is None:
                        check(len(record) < len(code), "short record")
                        digit = code[len(record)]
                    else:
                        digit = int(bool(original & b))
                    record.append(digit)
                    used |= b
                    known = (known | b) if digit else (known & ~b)
                if known & b and j not in found:
                    found.add(j)
                    queue.append(j)
        if original is not None:
            return tuple(record)
        check(len(record) == len(code), "trailing record bits")
        return swap(spins, found & self.core), known

    def audit(self, label, pinned_rim, outside):
        law = self.reference(pinned_rim, outside)
        total = sum(law.values())
        # A second calculation without bond variables or pair weights.
        partitions = []
        for shift in (0, 1):
            inner = tuple((v >> shift) & 1 for v in pinned_rim)
            exterior = tuple((v >> shift) & 1 for v in outside)
            partition = 0
            for vals in product((0, 1), repeat=self.n-len(inner)):
                z = vals+inner
                same = sum(z[i]==z[j] for i,j in self.edges)
                same += sum(z[i]==exterior[j] for i,j in self.ext)
                partition += 2**same
            partitions.append(partition)
        check(total == partitions[0]*partitions[1], "spin partition functions")
        unmarked_mean = [0]*self.n
        image_mass, codes = Counter(), defaultdict(set)
        de = changes = records = neg_cost = inner_cost = closed_count = 0
        opposite_open = swaps = distinct_free = 0
        first_open = short = dropped = wrong_flip = None
        forward = {}
        for state, weight in law.items():
            s, flags = state
            neg, pos, free = self.components(s, flags)
            for i, value in enumerate(s):
                if i not in neg and i not in pos:
                    unmarked_mean[i] += weight*((value==1)-(value==2))
            for block in free:
                flipped = (swap(s, block), flags)
                check(law.get(flipped) == weight, "unmarked flip weight")
                check(self.components(*flipped)[:2] == (neg, pos), "flip marks")
                swaps += 1
            if free:
                all_free = set().union(*free)
                check(law.get((swap(s, all_free), flags)) == weight, "joint flip")
                distinct_free += int(len(free) > 1)
            opposite = (0 in neg and 1 in pos) or (1 in neg and 0 in pos)
            image = self.transform(s, flags, neg)
            after, new = image
            check(image in law, "illegal image")
            check((new ^ flags) & ~self.cross == 0, "noncrossing changed")
            check(after[2:] == s[2:], "outside changed")
            code = self.explore(image, original=flags)
            check(self.explore(image, code=code) == state, "inverse failed")
            check(len(code) <= 6*len(neg & self.cost), "record too long")
            check(code not in codes[image], "two inputs share a code")
            codes[image].add(code)
            forward[state] = image
            image_mass[image] += weight
            removed = (flags ^ new).bit_count()
            check(weight == law[image]*3**removed, "likelihood change")
            de += weight*opposite
            records += weight*len(code)
            neg_cost += weight*len(neg & self.cost)
            inner_cost += weight*len(neg & self.core)
            closed_count += weight*removed
            changes += weight*(int(eligible(*after[:2]))-int(eligible(*s[:2])))
            if opposite and removed:
                opposite_open += 1
                first_open = ((after, flags), image)
                short = (image, code[:-1])
            if (neg & self.core) and wrong_flip is None:
                bad = (swap(s, neg & self.core), flags)
                if law.get(bad) != weight:
                    wrong_flip = (bad, weight)
        check(de > 0 and opposite_open > 0, "vacuous contacts or exits")
        check(swaps and distinct_free, "vacuous flip test")
        check(not any(unmarked_mean), "uncancelled unmarked spin")
        check(changes == de, "eligibility increment")
        for image, cset in codes.items():
            seq = sorted(cset)
            for a, b in zip(seq, seq[1:]):
                check(a != b[:len(a)], "not prefix free")
            if len(seq) > 1:
                dropped = (image, seq[0], seq[1])
        check(dropped is not None, "need actual information loss")
        reject(lambda: check(first_open[0] in law, "unclosed crossing"), "unclosed edge")
        reject(lambda: self.explore(short[0], code=short[1]), "deleted bit")
        reject(lambda: check(self.explore(dropped[0], code=dropped[1]) ==
                             self.explore(dropped[0], code=dropped[2]),
                             "empty record collision"), "forget record")
        check(wrong_flip is not None, "missing marked-flip witness")
        reject(lambda: check(law.get(wrong_flip[0]) == wrong_flip[1],
                             "marked cluster incorrectly free"), "marked flip")

        # Exact reference and image bond biases, scaled by 4.
        def bias(dist):
            return sum(w*(4*(flags & 1)-3*int(eligible(*s[:2])))
                       for (s, flags), w in dist.items())
        check(bias(law) == 0 and bias(image_mass) == -3*de, "bond bias")
        reject(lambda: check(bias(image_mass) == 0, "image was not product"),
               "forget eligibility increment")

        # Since the exterior is fixed by the map, this is precisely the
        # exterior-averaged conditional relative entropy.
        dlo = dhi = llo = lhi = 0
        for image, num in image_mass.items():
            a, b = log_ratio(num, law[image])
            dlo += num*a
            dhi += num*b
        for state, num in law.items():
            a, b = log_ratio(image_mass[forward[state]], num)
            llo += num*a
            lhi += num*b
        lo2, hi2 = ilog(2)
        lo3, hi3 = ilog(3)
        check(llo + closed_count*lo3 <= dhi and
              dlo <= lhi + closed_count*hi3, "entropy decomposition")
        check(lhi <= records*lo2, "conditional code entropy")
        check(dhi <= records*lo2 + 2*lo2*6*inner_cost, "upper entropy")
        check(dhi <= 18*lo2*neg_cost, "C1 upper")
        check(8*total*dlo >= 9*de*de*SCALE, "Pinsker lower")
        check(dhi-dlo < total*10**4, "log interval too wide")
        print(label, "states", len(law), "contacts_with_open_exit", opposite_open,
              "free_flips", swaps, "max_preimages", max(map(len, codes.values())),
              "d", F(de,total), "floor_1e12_D", dlo*10**12//(total*SCALE))
        check(dlo*10**12//(total*SCALE) == dhi*10**12//(total*SCALE),
              "ambiguous printed floor")
        return F(de,total), F(dlo,total*SCALE), F(dhi,total*SCALE), F(neg_cost,total)

def contact_checks():
    # A genuine 2 x 5 nearest-neighbour strip with fixed end columns.
    # The inner 2 x 3 region is sampled in full. Its four rim sites are free.
    strip = Motif([(x,y) for x in (0,-1,1) for y in (0,1)],
                  [(x,y) for x in (-2,2) for y in (0,1)])
    check(len(strip.edges) == 7 and strip.cross.bit_count() == 4, "strip geometry")
    # A shared fair exterior label picks opposite X,Y boundary data. In
    # particular their leftmost exterior spins have covariance -1.
    rows = [strip.audit("strip_"+str(i), (), boundary)
            for i,boundary in enumerate(((2,2,1,1),(1,1,2,2)))]
    d, lo, hi, count = (sum(vals)/len(rows) for vals in zip(*rows))
    check(2*P**2*d*d <= lo and hi <= 18*LOG2[0]*count, "correlated mixture")
    print("correlated_exteriors", "d", d, "C1", "pass")

    # Conditional fibre in the actual cubic lattice. Delta is the adjacent
    # core pair and all of its ten outer neighbours. The rim spins are held
    # fixed here. All compatible internal bond configurations, including
    # rim-to-rim bonds, are summed. The full strip checks above are separate.
    core = [(0,0,0),(1,0,0)]
    def shell(vertices):
        return sorted({tuple(x[t] + step*(t==j) for t in range(3))
                       for x in vertices for step in (-1,1) for j in range(3)}
                      - set(vertices))
    rim = shell(core)
    outer = shell(core+rim)
    cube = Motif(core+rim, outer)
    check(len(rim) == 10 and cube.cross.bit_count() == 10 and
          len(cube.edges) == 15, "cubic geometry")
    pins = tuple(2 if x<=0 else 1 for x,y,z in rim)
    cube.audit("cubic_fibre", pins, (3,)*len(outer))


def arm_checks():
    # For the radius-two l1 ball, fix the 18 outer spins of each copy.
    # Given the central spin, its six neighbours become independent.
    near = [x for x in product(range(-1,2), repeat=3) if sum(map(abs,x))==1]
    shell = [x for x in product(range(-2,3), repeat=3) if sum(map(abs,x))==2]
    inds = [tuple(j for j,y in enumerate(shell) if metric(x,y)==1) for x in near]
    check(len(shell) == 18 and all(len(v)==5 for v in inds), "arm geometry")
    plus = (1,)*len(shell)
    patterns = {plus, (-1,)*len(shell)}
    for j in range(3):
        for cutoff in (-1,0,1,2):
            patterns.add(tuple(1 if x[j]>=cutoff else -1 for x in shell))
    patterns.add(tuple(1 if max(map(abs,x))==2 else -1 for x in shell))
    patterns.add(tuple(-1 if max(map(abs,x))==2 else 1 for x in shell))
    for j in range(len(shell)):
        patterns.add(tuple(1 if k!=j else -1 for k in range(len(shell))))
    patterns = sorted(patterns)

    @lru_cache(maxsize=None)
    def law(sphere):
        # Weights of centre and six neighbours in each copy.
        totals, probs = {}, {}
        for root in (1,-1):
            tot = 1
            for i, neighbours in enumerate(inds):
                pos = int(root==1)+sum(sphere[j]==1 for j in neighbours)
                weights = {1:2**pos, -1:2**(6-pos)}
                tot *= sum(weights.values())
                for spin in (1,-1):
                    probs[root,i,spin] = F(weights[spin],sum(weights.values()))
            totals[root] = tot
        p = F(totals[1],totals[1]+totals[-1])
        return p, probs

    @lru_cache(maxsize=None)
    def positive(x, y):
        px, nx = law(x)
        py, ny = law(y)
        no = F(1)
        for i, neighbours in enumerate(inds):
            out = sum(x[j]==1 and y[j]==-1 for j in neighbours)
            # Distinct outer vertices can be shared by neighbours, but all
            # their spins are fixed and the incident edge uniforms are fresh.
            no *= 1 - nx[1,i,1]*ny[-1,i,-1]*P*(1-(1-P)**out)
        return px*(1-py)*(1-no)

    both = 0
    witness = None
    pp = law(plus)[0]
    for x,y in product(patterns, repeat=2):
        px, py = law(x)[0], law(y)[0]
        a, b = positive(x,y), positive(y,x)
        check(a-b == px-py, "arm signed difference")
        check(a <= positive(plus,y) == pp-py, "raise X exterior")
        check(b <= positive(plus,x) == pp-px, "raise Y exterior")
        check(positive(x,plus) == 0, "wrong sign at plus sphere")
        check(a+b <= 2*pp-px-py, "sum of arm bounds")
        if a and b:
            both += 1
            if px == py:
                witness = a, b, px, py
    check(witness is not None, "equal-mean counterexample required")
    a, b, px, py = witness
    reject(lambda: check(a+b == abs(px-py), "two signs cancel"),
           "unsigned arm equals absolute mean difference")
    print("cubic_radius_2", "boundary_pairs", len(patterns)**2,
          "two_signs", both, "equal_mean_positive_arm", a)


if __name__ == "__main__":
    contact_checks()
    arm_checks()
    print("PASS exact contact, entropy, prefix, flips, arms and negative controls")
