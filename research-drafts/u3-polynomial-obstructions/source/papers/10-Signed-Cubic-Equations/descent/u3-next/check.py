"""Run from this folder with leancap-run python3 -B check.py."""
from pathlib import Path
from fractions import Fraction
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from itertools import product

source = Path(__file__).with_name("tangent.cpp").read_text()
assert all(y % 3 == z % 3 == 1 for x, y, z in product(range(9), repeat=3)
           if (y*z*(y+z) - (6*x+1)*x*x - 1) % 9 == 0)
assert Fraction(1799, 100)**6 > Fraction(8**5*793800, 2**10)
assert 2*(6723780+3500) < 624*21605
assert 6723780+3500 < 315*21604
assert 8*315**2 == 793800
proof_checks = 0
for x,y,z in product(range(-4,5), repeat=3):
    U = 18*x+1
    d = 8*y+5*z-U
    j = 2*y-z
    F = y*z*(y+z) - (6*x+1)*x*x - 1
    A = 6723780*d*d-9075780
    B = -2101723*d**3+8294769*d+3093933402
    v = 3087*U*d+400*d*d+2940*d*j-21609*j*j+3087
    w = d*(3087*U+2687*d-2940*j)
    Q = 21609*j*j-5880*d*j+2287*d*d-3087
    assert w-v == Q
    assert v*w-d*(A*j+B) == 3*1029**2*d*972*F
    for s in (v, -w):
        a = 21609*s
        b = -d*(5880*s+A)
        c = s*(s+2287*d*d-3087)-d*B
        assert a*j*j+b*j+c == 3*1029**2*d*972*F
    proof_checks += 1

for x,e,f in product(range(-4,5),repeat=3):
    t = 4+8*e+5*f-6*x
    r = 8+15*e+9*f-11*x
    U = 18*x+1
    d = 3*t
    j0 = -11*(d+1)
    j = 1+6*e-3*f
    assert j-j0 == 18*r
    v = 3087*U*d+400*d*d+2940*d*j-21609*j*j+3087
    v0 = 3087*d+400*d*d+2940*d*j0-21609*j0*j0+3087
    assert v-v0 == 7938*(21*x*t+20*t*r+1078*(3*t+1)*r-882*r*r)
    assert (3087*(U-1)-2940*(j-j0)) % 2646 == 0
    proof_checks += 1
print("identity checks", proof_checks)

# Make independent positive controls by changing only the constant on
# the right. The test enlarges the scan interval to reach the known v.
controls = {
    7: [(-1,1,-2),(-1,-2,1),(-1,1,1)],
    13: [(1,1,4),(1,4,1),(1,-5,1),(1,1,-5),(1,-5,4),(1,4,-5)],
    -5: [(1,1,1),(1,-2,1),(1,1,-2),(-25,-5,-134),(-25,-134,-5),(-25,139,-5)],
}
with TemporaryDirectory() as folder:
    path = Path(folder)
    for K, triples in controls.items():
        cpp = source.replace('x*x-1)%p','x*x-('+str(K)+'))%p')
        cpp = cpp.replace('x*x+1) continue','x*x+('+str(K)+')) continue')
        cpp = cpp.replace('3093933402L',str(3*1029**2*(2+972*K))+'L')
        cpp = cpp.replace('std::cout<<"point "', 'std::cout<<(second?"w ":"v ")')
        cpp = cpp[:cpp.index('int main(')]
        cpp += 'int main() { for (int p : primes) filters.emplace_back(p);\n'
        for x,y,z in triples:
            assert y*z*(y+z)==(6*x+1)*x*x+K and y%3==z%3==1
            U = 18*x+1
            d = 8*y+5*z-U
            j = 2*y-z
            v = 3087*U*d+400*d*d+2940*d*j-21609*j*j+3087
            w = d*(3087*U+2687*d-2940*j)
            assert v and w
            cpp += f'search({d}, {abs(v)}L); recover({d}, {-w}L, true);\n'
        cpp += '}\n'
        (path/'positive.cpp').write_text(cpp)
        run(['g++','-O3','-std=c++17','-Wall','-Wextra','-fsanitize=undefined',
             '-fno-sanitize-recover=all',str(path/'positive.cpp'),'-lgmpxx','-lgmp',
             '-o',str(path/'positive')], check=True)
        rows = check_output([str(path/'positive')], text=True).splitlines()
        for triple in triples:
            for branch in ('v', 'w'):
                assert branch + ' %d %d %d'%triple in rows, (branch, triple, rows)
        print("constant", K, "recovered by both branches", len(triples))

log = Path(__file__).with_name('scan.txt')
if log.exists():
    data = [r.split() for r in log.read_text().splitlines()]
    expected = ['D','rows','words','local','exact','companion','hits']
    for i,row in enumerate(data):
        assert row[:1]+row[3::2] == expected
        assert tuple(map(int,row[1:3]))==(50000*i+1,50000*(i+1))
        assert int(row[-1])==0
    assert len(data)==20
    print(dict(zip(expected[1:],(sum(int(r[j]) for r in data) for j in range(4,15,2)))))
