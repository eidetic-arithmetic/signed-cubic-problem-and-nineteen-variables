import subprocess
from decimal import Decimal,localcontext
from pathlib import Path
d=Path(__file__).resolve().parent
def cap(x):
    with localcontext() as ctx:
        ctx.prec=60
        # Certify h <= x^(1-10^-7) < h+1 via natural logs
        X=Decimal(x)
        t=X.ln()*Decimal('.9999999')
        h=int(t.exp())
        assert Decimal(h).ln()+Decimal('1e-50')<t<Decimal(h+1).ln()-Decimal('1e-50')
        return str(h)
def floorpow(x,a):
    lo,hi=0,x
    while hi-lo>1:
        m=(lo+hi)//2
        if m**200<=x**a:lo=m
        else:hi=m
    return str(lo)
xs=[10**i for i in range(4,11)]
subprocess.run([str(d/'det')]+[a for x in xs for a in [str(x),cap(x),floorpow(x,99),floorpow(x,101)]],check=True)
