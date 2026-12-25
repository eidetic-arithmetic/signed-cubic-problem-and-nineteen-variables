import csv
from pathlib import Path
d=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(d/'counts.csv')))
assert len(rows)==21
for i,n in enumerate([-38,-113,-237,623,-6935,-208295,167902]):
 a=rows[3*i:3*i+3]
 for j,r in enumerate(a,1):
  x,k,p,m,b,c,v=map(int,r.values())
  assert x==10**(4+i) and j==k and p-m==b-c==v
 assert sum(int(r['net']) for r in a)==n
 print(x,n)
