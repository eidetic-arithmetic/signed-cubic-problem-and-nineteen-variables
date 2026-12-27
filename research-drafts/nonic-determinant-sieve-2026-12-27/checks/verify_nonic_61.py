"""Fourth-prime certificate. Run beside the original verifiers.
Signature and tangent computations adapted from verify_nonic_kummer_translations.py.
"""
from verify_nonic_positive_rank import B,u,e,f,z,N
from verify_nonic_kummer_translations import *
from verify_nonic_positive_rank import unique_octic, local_cone,singular_points
def kummer_values(fs,center,hom,coeff,points,p):
    vals=values(coeff,hom,points,p)
    base=np.flatnonzero(~vals.any(axis=1))
    # At a smooth base branch every ambient derivative is the section value
    # multiplied by the same conormal, after restriction to surface tangents.
    # Batched gradients also include the cubic surface tangent equations.
    grads=np.zeros((len(base),4,6),dtype=np.int64)
    for j in range(6):
        use=np.array([i for i,m in enumerate(hom) if m[j]],dtype=int)
        exps=[]
        for i in use:
            m=list(hom[i]);m[j]-=1;exps.append(tuple(m))
        grads[:,:,j]=values(coeff[use]*np.array([hom[i][j] for i in use])[:,None]%p,
                            exps,points[base],p)
    js=np.array([eval_polys([(m,int(c)%p) for m,c in g.diff(v).terms()],points[base],p)
                 for g in fs for v in variables]).T.reshape(-1,3,6)
    for n,i in enumerate(base):
        if tuple(points[i])==tuple(center):
            lead=formal_matrix(fs,center,hom,6,p)[-7:]@coeff%p
        else:
            tangents=kernel(js[n],p)
            lead=tangents.T@grads[n].T%p
        rr,piv=rr_mod(lead,p)
        assert len(piv)==1,(p,tuple(points[i]),len(piv))
        vals[i]=rr[0]
    groups=defaultdict(list)
    for j,row in enumerate(vals):
        groups[normalize(row,p)].append(j)
    counts=Counter(map(len,groups.values()))
    print(p,'Kummer fibers',sorted(counts.items()),'base values',len(base),flush=True)
    return groups,base

p=61;fs=equations();points=enumerate_points(fs,p)
det=eval_polys([(m,int(a)%p) for m,a in matrix.det().as_poly(*variables).terms()],points,p)
print(len(points),counts(p),Counter(pow(int(x),20,p) for x in det),flush=True)

assert len(points)==len(set(map(tuple,points)))==3440
assert counts(p)==(56,3744) and gcd(3379,258169440035)==1
assert sp.Poly.from_list(SEXTIC,z,modulus=p).is_irreducible
assert Counter(pow(int(x),20,p) for x in det)=={0:62,1:1102,13:1160,47:1116}
def smooth_model(fs,pts,p):
    def val(g,P):
        return eval_polys([(m,int(c)%p) for m,c in g.terms()],P,p)
    assert all(not np.any(val(g,pts)) for g in fs)

    js=np.array([val(g.diff(v),pts) for g in fs for v in variables]).T.reshape(-1,3,6)
    smooth=np.zeros(len(pts),dtype=bool)
    for a,b,c in combinations(range(6),3):
        u,v,w=js[:,:,a],js[:,:,b],js[:,:,c]
        smooth|=np.sum(u*np.cross(v,w),axis=1)%p!=0
    assert np.all(smooth)


smooth_model(fs,points,p)
allpoints=points
def slice_count():
    fs=equations(); at=dict(zip(variables,[1,1,1,0,0,0]))
    jac=sp.Matrix([[g.as_expr().diff(v).subs(at) for v in variables[1:]] for g in fs])
    a=np.array(jac).astype(object)
    linear=np.array([int(sp.Matrix(a[:,[0,1,j]]).det())%p for j in (2,3,4)])
    assert any(linear)
    def direction(row):
        return normalize(row[-3:],p) if any(row[-3:]) else None
    detpoly=matrix.det().as_poly(*variables)
    dets=eval_polys([(m,int(c)%p) for m,c in detpoly.terms()],allpoints,p)
    allowed={direction(v) for v,d in zip(allpoints,dets) if d==0 or pow(int(d),(p-1)//3,p)==1}
    assert sum(not any(v[-3:]) for v in allpoints)==1
    chars=np.array([pow(int(d),(p-1)//3,p) for d in dets])
    dirs=[direction(v) for v in allpoints]
    resolved=np.array([d is not None and linear@d%p!=0 and d not in allowed for d in dirs])
    assert not np.any((chars==1)&resolved)

    return int(sum(resolved))
assert slice_count()==1638
print('Whole slices certified: 1638',flush=True)
from verify_nonic_positive_rank import B,u,e,f,z,N
boundary=points[det==0]
mark_b = 2*(N-1) - (N-2)*z**3
marks = sp.Poly(B.subs({u: 1, e: z, f: mark_b}), z, modulus=p)
factors = marks.factor_list()[1]
assert sorted((q.degree(), n) for q, n in factors) == [(2, 1), (3, 1), (4, 1)]
quadratic = next(q for q, n in factors if q.degree() == 2)
mark = [1, z**2, mark_b**2, z, mark_b, z*mark_b]
reduced = [sp.Poly(v, z, modulus=p).rem(quadratic) for v in mark]
line = np.array([[int(poly.nth(i)) % p for poly in reduced] for i in range(2)])
assert np.array_equal(rr_mod(line, p)[0], rr_mod(boundary, p)[0])
points=points[det!=0]
zero=(1,1,1,0,0,0)
section=unique_octic(fs,p)
_,cone=local_cone(zero,section,fs,p,8)
assert cone.degree()==8 and cone.is_sqf
assert not any(eval_polys(section,boundary,p))
from verify_nonic_positive_rank import check_boundary_orders
check_boundary_orders(fs,section,boundary,p)
ss=singular_points(fs,section,points[eval_polys(section,points,p)==0],p)
assert ss=={zero,(1,33,47,56,18,50)}
O,hom=octics(fs,p)
adj=[set() for x in points]
for center in [zero,*sorted(ss-{zero})]:
 co=kummer_system(fs,center,hom,O,p)
 groups,base=kummer_values(fs,center,hom,co,points,p)
 assert len(base)==57 and Counter(map(len,groups.values()))=={1:2,2:1688}
 print('singletons',[points[g[0]] for g in groups.values() if len(g)==1],flush=True)
 print('zero maps',[points[g] for g in groups.values() if any(tuple(points[i])==zero for i in g)],flush=True)
 for g in groups.values():
  if len(g)==2:
   a,b=g;adj[a].add(b);adj[b].add(a)
rem=set(range(len(points)));sizes=[]
while rem:
 q=[rem.pop()];n=0
 while q:
  x=q.pop();n+=1
  q.extend(adj[x]&rem);rem-=adj[x]
 sizes.append(n)
print(sorted(sizes,reverse=True)[:10])

assert sorted(sizes)==[438,2940]
