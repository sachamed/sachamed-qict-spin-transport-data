from first_passage import first_passage
from itertools import product
from math import inf
# Each possible threshold status is represented by one endpoint of its interval.
values=[0.,.25,.5,.75,1.]
intervals=[(a,b) for a in values for b in values if a<=b]
n=0
for grid in product(intervals,repeat=3):
    l,u=zip(*grid)
    for threshold in (.25,.5,.75,1.):
        early,late=first_passage([0,1,2],l,u,threshold)
        possible=[next((k for k,v in enumerate(x) if v>=threshold),inf) for x in product(*[(a,b) for a,b in grid])]
        assert (early,late)==(min(possible),max(possible));n+=1
for bad in [([1,0],[0,0],[1,1],.5),([0],[.6],[.5],.5),([0],[0],[1],0),([0],[0],[float('nan')],.5)]:
    try:first_passage(*bad)
    except ValueError:pass
    else:raise AssertionError('Invalid grid accepted')
print(n,'exhaustive interval cases and four invalid-input cases verified.')
