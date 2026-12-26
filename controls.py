"""Malformed, planar, singular and square-speed controls for the exclusion test."""
from verify import exclude,need
from pathlib import Path
import json
a,b=json.loads(Path("curves.json").read_text())
circle=[[1,1,0,0,0,1,0]]
cusp=[ [1,2,0,0,0,2,0], [2,0,0,1,0,-1,0] ]
cusp_pi=[ [1,2,0,0,0,2,0], [2,0,0,1,0,1,0] ]
constant=[[1,0,-3,-6,3,0,0],[3,0,-1,0,1,0,0]]
knotted_square=[
 [2,1200,0,0,0,1200,0],
 [3,0,0,0,0,0,160],
 [4,6,0,0,0,-6,0],
 [5,96,0,0,0,96,0],
 [6,0,0,0,0,0,8],
 [8,3,0,0,0,3,0]]
bad=[None,[],circle,cusp,cusp_pi,constant,knotted_square,
     [[True]+a[0][1:]]+a[1:],a+a,a[::-1],a+[b[-1][:-1]],
     a+[[25,1,0,0,0,0,0]],[a[0][:1]+[10**10]+a[0][2:]]+a[1:]]
for item in bad:
    try:exclude(item)
    except ValueError:continue
    raise ValueError("false exclusion")
need(exclude([[row[0]]+[-3*t for t in row[1:]] for row in a])==exclude(a))
print("rejected",len(bad),"negative controls and accepted a rescaled example")
