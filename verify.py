"""Sufficient exclusion test for nonplanar trigonometric curves, Section 6."""
from pathlib import Path
import json,sys
import sympy as s

def need(v):
    if not v:raise ValueError("invalid or inconclusive exclusion record")

def exclude(rows):
    need(type(rows) is list and 1<=len(rows)<=24)
    for r in rows:
        need(type(r) is list and len(r)==7)
        need(all(type(v) is int and abs(v)<=10**8 for v in r))
    orders=[r[0] for r in rows]
    n=orders[-1]
    need(orders==sorted(set(orders)) and orders[0]>=1 and n<=24)
    need(s.Matrix([row[i:i+3] for row in rows for i in (1,4)]).rank()==3)
    t=s.Symbol('t')
    d=1+t*t
    # t=tan(angle/2), velocity still differentiated in the original angle.
    v=s.zeros(3,1)
    for row in rows:
        j=row[0]
        cs=sum(s.binomial(2*j,h)*(-1)**(h//2)*t**h for h in range(0,2*j+1,2))
        sn=sum(s.binomial(2*j,h)*(-1)**(h//2)*t**h for h in range(1,2*j+1,2))
        v+=j*d**(n-j)*(cs*s.Matrix(row[4:])-sn*s.Matrix(row[1:4]))
    P=s.Poly(v.dot(v),t,domain=s.QQ)
    # Positive at angle pi and everywhere on the real affine chart.
    need(P.degree()==4*n and P.LC()>0)
    need(P.count_roots(-s.oo,s.oo)==0)
    parts=P.sqf_list()[1]
    odd=sum(f.degree() for f,k in parts if k%2)
    need(odd>0)
    return n,P.degree(),odd

def run(path):
    data=json.loads(Path(path).read_text())
    need(type(data) is list and 1<=len(data)<=100)
    for i,row in enumerate(data,1):
        n,degree,k=exclude(row)
        print('curve',i,'highest order',n,'speed numerator degree',degree,'odd roots',k)
if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else "curves.json")
