import csv,json,tempfile
from pathlib import Path
from four_preparation_acquisition import freeze,analyze
with tempfile.TemporaryDirectory() as d:
    s=Path(d)/'schedule.csv';p=Path(d)/'plan.json';freeze(s,p);plan=json.loads(p.read_text());rows=list(csv.DictReader(s.open()))
    def shots(k):
        return [dict(z,accepted='1',bits_q0_to_q7='00000000' if a<k else '00100000') for a,z in enumerate(rows)]
    assert analyze(plan,s,shots(794))['reject_permutation_null']
    assert not analyze(plan,s,shots(795))['reject_permutation_null']
    r=shots(0);r[0]['accepted']='0';assert analyze(plan,s,r)['positive_upper_completed']==1
    for broken in (r[:-1],r+[r[-1]], [dict(r[0],preparation='999')]+r[1:]):
        try:analyze(plan,s,broken)
        except ValueError:pass
        else:raise AssertionError('Invalid acquisition accepted')
print('Four-preparation acquisition: boundary, rejection and schedule checks passed.')
