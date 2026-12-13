"""Numerical checks for Taylor-FirstZero.pdf. Run with Python 3.10+ (no dependencies).
Counts and penultimate-state probabilities use exact integers until display.
"""
from decimal import Decimal as D, getcontext
from functools import cache
from math import comb
from sys import argv

getcontext().prec = 55
PI = D('3.14159265358979323846264338327950288419716939937510582097494')
L = D(2).ln()
C = 2*(2*PI).sqrt()/L*(D(5)/12-L**2/24).exp()
B = 25*L**2/24-D(1)/3
G = B*B/2-D(29)/360-L**2+L**3+L**4/2880

@cache
def direct(state):
    """Count all leaf paths recursively, grouping coordinate permutations."""
    if state[0] == 0:
        return 1, 0
    all_paths = all_ones = 0
    for mask in range(1,1<<len(state)):
        after = tuple(sorted(v-((mask>>i)&1) for i,v in enumerate(state)))
        paths, visits = direct(after)
        all_paths += paths
        all_ones += visits
    if state[-1] == 1:
        all_ones = all_paths
    return all_paths, all_ones

def exact(n, m=None):
    """Return leaf count and count of leaves whose parent is all ones.
    If F(k) allows empty rows, its j-th forward difference at 0 counts
    histories of j nonempty rows. The coefficients of sum_{j=0}^N (z-1)^j
    are computed in descending order via multiplication by (z-2).
    """
    m = n - 1 if m is None else m
    N = n*m
    c, b = 1, N+1
    internal = full = 0
    for k in range(N,-1,-1):
        top = comb(k,m)
        row = sum(comb(k,r) for r in range(min(m,k)+1))
        internal += c*row**n
        full += c*top**n
        c = 2*c - b
        if k:
            b = -b*k//(N+2-k)
    assert c == 1
    return 1+((1<<n)-2)*internal, ((1<<n)-1)*full

def show(n):
    a, f = exact(n)
    scale = D(n)**(D(n)*n-D('1.5')*n+1)/(PI**(D(n)/2)*L**(n*(n-1)))
    ratio = a/scale
    r = ratio/C
    terms = [D(1), 1+B/n, 1+B/n+G/n**2]
    errs = [abs(1-u/r) for u in terms]
    print(f'{n:4} {ratio:.10f} {n*n*(r-1-B/n): .9f} {D(f)/a:.9f} ',
          ' '.join(f'{err:.6E}' for err in errs), flush=True)

def rectangular(n,m):
    a,f = exact(n,m)
    rho = D(m)/n
    N = n*m
    # At u=t=1 the factors exp(L) and 1/(1+u) cancel.
    from math import factorial
    main = (D(2)**(n-D(m-1)/2) * D(factorial(N)) /
            (D(factorial(m))**n * L**(N+1)) * (-rho*L**2/24).exp())
    Q = -L**2/rho + (1/rho-1)*L**2/24 + L**3 + rho*L**4/2880
    pred = main*(L**2/n+Q/n**2).exp()
    p = D(f)/a
    print(f'{n:4} {m:4} {abs(1-pred/a):.7E} {p:.9f} {n*(1-2*p):.9f}',flush=True)

if __name__ == '__main__':
    for n, known in enumerate([1,1,13,5419,328504401,7622403922836151,
                                125076804896889941384267749]):
        if n:
            assert exact(n) == direct((n,)*n)
            assert exact(n)[0] == known
    for n in range(1,6):
        for m in range(7):
            assert exact(n,m) == direct((m+1,)*n)
    print('Direct recursion agrees on the diagonal through n=6 and on 35 rectangles.')
    print('C =', C, '\nbeta =',B,'\ngamma =',G)
    print('   n   a(n)/scale   scaled residual   P(all ones)  error0 error1 error2')
    for n in (map(int,argv[1:]) if argv[1:] else [8,16,32,64,100,128]):
        show(n)
    if not argv[1:]:
        print('   n    m   relative error  P(all ones)  n*(1-2P)')
        for n in [16,32,64]:
            for m in [n//2,2*n]:
                rectangular(n,m)
