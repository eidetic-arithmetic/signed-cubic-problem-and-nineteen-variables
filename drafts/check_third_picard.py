"""Rebuild all lines and compute integral cohomology on the boundary quotient."""
from itertools import combinations, permutations, product
from sympy import Matrix, eye, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_form

p = 31
roots = [z for z in range(p) if (6*z**3 + z*z + 1) % p == 0]
assert len(roots) == 3
diff = [(roots[(i+1)%3]-roots[(i+2)%3]) % p for i in range(3)]
delta = diff[0]*diff[1]*diff[2] % p
lam = next(x for x in range(p) if (x**3*delta+6) % p == 0)
omega = next(x for x in range(2,p) if x**3 % p == 1)


def projective(v):
    scale = pow(next(x % p for x in v if x % p), -1, p)
    return tuple(x*scale % p for x in v)


def points(A, B):
    return {projective([x+h*y for x,y in zip(A,B)]) for h in range(p)} | {projective(B)}


lines = {}
for row,i in product(range(3), repeat=2):
    A = [(0,1),(1,0),(1,-1)][row]
    lines['E',row,i] = points([*A,0,0], [0,0,roots[i],1])
for perm,k in product(permutations(range(3)),range(3)):
    q = lam * omega**k
    A = [q*diff[i] for i in perm[:2]]
    B = [-q*diff[i]*roots[i] for i in perm[:2]]
    lines['L',perm,k] = points([*A,1,0],[*B,0,1])
names=list(lines)
assert len({frozenset(l) for l in lines.values()})==27
for line in lines.values():
    assert len(line)==32 and all((y*z*(y+z)-6*t**3-t*t*w-w**3)%p==0 for y,z,t,w in line)
I=Matrix(27,27,lambda i,j:-1 if i==j else int(bool(lines[names[i]] & lines[names[j]])))
assert I.rank()==7 and all(sum(I.row(i))==9 for i in range(27))
six=next(ss for ss in combinations(range(27),6)
         if all(I[i,j]==0 for i,j in combinations(ss,2)))
bridge=next(i for i in range(27) if sum(I[i,j] for j in six)==2)
met=[j for j in six if I[bridge,j]]
def coordinates(i):
    mult=[I[i,j] for j in six]
    assert (1+sum(mult))%3==0
    return Matrix([(1+sum(mult))//3,*[-m for m in mult]])
classes=[coordinates(i) for i in range(27)]
basis=Matrix.hstack(classes[bridge]+sum((classes[j] for j in met),zeros(7,1)),
                    *(classes[j] for j in six))
assert basis==eye(7)
boundary=Matrix([3]+[-1]*6)
def quotient(v):
    return Matrix([v[0]+3*v[6],*(v[i]-v[6] for i in range(1,6))])
actions=[]
for perm,shift,eps in product(permutations(range(3)),range(3),[1,-1]):
    def send(label):
        kind,i,j=label
        if kind=='E':
            return names.index((kind,i,perm[j]))
        return names.index((kind,tuple(perm[z] for z in i),(eps*j+shift)%3))
    im=[classes[send(n)] for n in names]
    M=Matrix.hstack(im[bridge]+sum((im[j] for j in met),zeros(7,1)),*(im[j] for j in six))
    assert abs(M.det())==1 and M*boundary==boundary
    assert all(M*v==img for v,img in zip(classes,im))
    actions.append(Matrix.hstack(*(quotient(M[:,i]) for i in range(6))))
assert len({tuple(M) for M in actions})==36 and sum(actions,zeros(6))==zeros(6)
stack=Matrix.vstack(*(M-eye(6) for M in actions))
smith=smith_normal_form(stack,domain=ZZ)
diagonal=[abs(smith[i,i]) for i in range(6)]
print('theta modulo 31',roots,'lambda',lam,'omega',omega,
      'six skew lines',six,'bridge',bridge,'Smith',diagonal)
assert diagonal==[1]*6
