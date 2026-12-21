"""Check of thesis Eq. (C.6) (Vanhalst, PhD thesis p. 140) against a numerical integral of Eq. (C.3).

C.3: phi_{nl,k}(p) = sqrt(2/pi) int r^2 j_k(pr) f(r) R_nl(r) dr, f = sum_lambda a_lambda r^lambda exp(-b r^2) (C.2, Table C.1 row g),
R_nl from (C.4). C.6 is evaluated as printed, except that the summation index of the Laguerre sum is j everywhere (the
printed Gamma and 1F1 arguments carry an 'i', a typo for j). Result: agreement to the working precision (~1e-27).
Needs mpmath (pip install mpmath). Run: python3 c6_checks.py
"""
from mpmath import mp, mpf, quad, sqrt, pi, gamma, hyp1f1, exp, factorial, binomial, besselj, inf
mp.dps = 30
a = [1., 0.2426, -5.660, 125.5, -791.1, 2320., -3917., 4029., -2494., 847.2, -121.8]; b = mpf('3.871')   # thesis Table C.1, row g
def jk(k, x): return sqrt(pi/(2*x))*besselj(k+mpf(1)/2, x) if x != 0 else (1 if k == 0 else 0)
def L(n, l, j): return (-1)**j * binomial(n+l+mpf(1)/2, n-j)/factorial(j)       # a_{nl,j}
def R(n, l, r, nu):
    N = sqrt(2*factorial(n)/gamma(n+l+mpf(3)/2))
    s = sum(L(n, l, j)*(nu*r*r)**j for j in range(n+1))
    return N*nu**((l+mpf(3)/2)/2)*r**l*exp(-nu*r*r/2)*s
def f(r): return sum(a[i]*r**i for i in range(11))*exp(-b*r*r)
def numeric(n, l, k, p, nu):
    return sqrt(2/pi)*quad(lambda r: r*r*jk(k, p*r)*f(r)*R(n, l, r, nu), [0, 1, 2, 4, 8])
def thesis(n, l, k, p, nu, index_is_j=True):
    N = sqrt(2*factorial(n)/gamma(n+l+mpf(3)/2)); tot = 0
    for lam in range(11):
        for j in range(n+1):
            w = (3+2*j+l+lam+k)/mpf(2)
            tot += a[lam]*L(n, l, j)*mpf(2)**((2*j+l+lam-k)/mpf(2))*nu**(-mpf(3)/4-lam/mpf(2)-k/mpf(2))*(1+2*b/nu)**(-w)*gamma(w)/gamma(mpf(3)/2+k)*hyp1f1(w, mpf(3)/2+k, -p*p/(2*nu+4*b))
    return N*p**k*tot
worst = 0
for nu in (mpf('0.4'), mpf('0.9')):
    for n in range(3):
        for l in range(4):
            for k in range(max(0, l-2), l+3):
                for p in (mpf('0.3'), mpf('1.7')):
                    x, y = numeric(n, l, k, p, nu), thesis(n, l, k, p, nu)
                    worst = max(worst, abs(x-y)/(abs(x)+mpf('1e-12')))
print("max relative deviation printed C.6 (index i -> j) vs numerical integral:", worst)
