"""Exact endpoint arithmetic for the H6 extension. Reads the results of anchor.py.

This short test checks the implications of the table. It does not recreate the
operator reductions. Rebuild the table with anchor.py for a full finite check.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import hashlib

HERE = Path(__file__).resolve().parent
T0 = F('0.24983')
LAM = F('1.0005')
MID, TOP = F(1, 4), F(319, 1000)
PI_L, PI_U = F('3.14159265'), F('3.14159266')

def check(ok, message):
    if not ok:
        raise ArithmeticError(message)

def atan_bounds(q):
    # Alternating Taylor series at 1/q, through a negative and a positive term.
    term = lambda i: F((-1)**i, (2*i+1)*q**(2*i+1))
    s = sum(term(i) for i in range(12))
    return s, s + term(12)

def main():
    l5,u5 = atan_bounds(5)
    l239,u239 = atan_bounds(239)
    check(PI_L < 16*l5-4*u239 < 16*u5-4*l239 < PI_U, 'Machin bounds')
    check(0 < T0 < MID < TOP and 1 < LAM <= F(11,10), 'parameters')
    check(PI_L*TOP > LAM, 'high-temperature exponent')
    stamp = json.loads((HERE/'confirmation.json').read_bytes())
    table = (HERE/'computed.json').read_bytes()
    check(hashlib.sha256(table).hexdigest() == stamp['sha256'], 'table fingerprint')
    angular = F(stamp['angular'])
    check(0 < angular < F('6.4') and PI_U*LAM**2*angular < 128*T0, 'angular margin')
    rows = json.loads(table)
    endpts = ['-99','-1','0.25','0.75','1.25','1.75','2.25','3','4']
    todo = {('k_0.25_0.319_'+lo+'_'+hi+'.npz', F(lo), F(hi), F(mu))
            for lo,hi in zip(endpts, endpts[1:])
            for mu in ([hi] if lo == '-99' else [lo,hi])}
    check(len(todo) == len(rows) == 15, 'coverage')
    maxima = {t:F(0) for t in (T0,MID,TOP)}
    cutoffs = []
    for name,low,high,mu,k0,kl,kh in rows:
        todo.remove((name,F(low),F(high),F(mu)))
        a,b,c = map(F,(k0,kl,kh))
        check(min(a,b,c)>0, 'positive entries')
        k = (1-4*T0)*a + 4*T0*b
        for t,v in [(T0,k),(MID,b),(TOP,c)]:
            check(v*PI_U*LAM < 16*t, 'radial inequality for '+name+' mu='+mu)
            maxima[t] = max(maxima[t], v)
        cutoffs.append(a/(16/PI_U+4*(a-b)))
    check(not todo, 'omitted endpoints')
    print('PASS  8 chemical-potential cells, 15 endpoints, 45 strict radial inequalities')
    print('T0 =',T0,' lambda =',LAM,' exponent >=',LAM/4)
    for t,v in maxima.items():
        ceiling = (v*10**9//1+1)
        margin = ((16*t/(PI_U*LAM)-v)*10**9)//1
        print('T =',t,' max radial <',ceiling,'/ 10^9   slack >',margin,'/ 10^9')
    print('Angular norm sum <',angular*10**6//1+1,'/ 10^6')
    print('Largest affine cutoff for lambda=1 is below',max(cutoffs)*10**9//1+1,'/ 10^9')
    print('PASS  Machin bounds, angular inequality, high-temperature exponent')

if __name__ == '__main__':
    main()
