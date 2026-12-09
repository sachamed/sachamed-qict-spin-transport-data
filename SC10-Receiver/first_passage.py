"""Sharp first-passage identification on a complete, fixed observation grid."""
import math

def first_passage(depths, lower, upper, threshold):
    d,l,u=list(depths),list(lower),list(upper)
    if not d or len(d)!=len(l) or len(l)!=len(u) or not all(math.isfinite(x) for x in d+l+u):
        raise ValueError('Invalid grid or interval dimensions')
    if d!=sorted(set(d)) or d[0]<0 or not 0<threshold<=1 or any(not 0<=a<=b<=1 for a,b in zip(l,u)):
        raise ValueError('Invalid grid, intervals or threshold')
    early=next((t for t,b in zip(d,u) if b>=threshold), math.inf)
    late=next((t for t,a in zip(d,l) if a>=threshold), math.inf)
    return early,late

def describe(bounds):
    early,late=bounds
    if early==late==math.inf: return 'No crossing on the committed observation grid.'
    if early==late: return f'Certified first crossing on the committed grid: {early}'
    return f'First-crossing identification interval on the committed grid: [{early}, {late}]'
