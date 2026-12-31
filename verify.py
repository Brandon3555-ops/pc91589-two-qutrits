"""Exact check for PC-91589. Python 3.10+, standard library.

The only external inputs are the three JSON certificate datasets by
Song, Zong and Yang referenced in README.md. This implementation builds
the modified operator inequality for the upper-bound dual directly.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

REV = "482e41dfb6a325f00da84b2880bcff8eaf3f37dc"
DIGEST = {
    "dyadic": "d26f7c3fa65aaa83f88c207988851fb408bb1151f0281f13b1448842f23ba2d9",
    "middle": "6d670ac3e76de8101409fcee68bd1cd6c331ecb6b6b90e40e741e70c67064308",
    "upper":  "77abbf87c9abd40a5e608d1b58064daa5913e682cb6a82c5a6199bbe9bc132e9",
}
R = range(9)
# Rows of T expressed as (new coordinate, coefficient). Column order:
# 00,11,22,s01,s02,s12,a01,a02,a12. The last six columns have norm sqrt(2).
T = [[(0,1)],[(3,1),(6,1)],[(4,1),(7,1)],
     [(3,1),(6,-1)],[(1,1)],[(5,1),(8,1)],
     [(4,1),(7,-1)],[(5,1),(8,-1)],[(2,1)]]
N = (1,1,1,2,2,2,2,2,2)
ID = [(i,i,1) for i in R]
# Monomial indices for 1, x, y, t, x^2, y^2, t^2, xy, xt, yt.
MON = [(0,0),(0,1),(0,2),(0,3),(1,1),(2,2),(3,3),(1,2),(1,3),(2,3)]


def datasets(directory, download):
    for key,expected in DIGEST.items():
        name = key + ".json"
        file = directory / name
        if download and not file.exists():
            from urllib.request import urlopen
            url = f"https://raw.githubusercontent.com/wei-song527/qutrit-ppt-cost/{REV}/data/{name}"
            with urlopen(url, timeout=90) as reply:
                blob = reply.read()
            assert sha256(blob).hexdigest() == expected
            directory.mkdir(exist_ok=True, parents=True)
            with file.open("xb") as h:
                h.write(blob)
        data = file.read_bytes()
        assert sha256(data).hexdigest() == expected, file
        yield key, json.loads(data)


def z_unit(a,b):
    """Nonzero entries of T* Gamma(|a><b|) T."""
    i,j = divmod(a,3)
    k,l = divmod(b,3)
    return [(p,q,r*s) for p,r in T[3*i+l] for q,s in T[3*k+j]]


def choi(blocks,dim):
    # Output for each input matrix unit, scaled by Gram denominator squared.
    out = [[[] for _ in range(dim)] for _ in range(dim)]
    allocated = set()
    for block in blocks:
        ids = block["indices"]
        g = block["gram_numerators"]
        assert len(g) == len(ids) and len(g) > 0
        for index,vec in zip(ids,g):
            assert index not in allocated and 0 <= index < dim*9
            allocated.add(index)
            assert len(vec)==len(g[0]) and all(type(x) is int for x in vec)
        for i,u in zip(ids,g):
            a,p = divmod(i,9)
            for j,v in zip(ids,g):
                b,q = divmod(j,9)
                dot = sum(x*y for x,y in zip(u,v))
                if dot:
                    out[a][b].append((9*p+q,dot))
    assert len(allocated) == dim*9
    return out


def sparse_add(vec,scale,entries):
    for a,b,y in entries:
        vec[9*a+b] += scale*y


def through(vec,scale,op,entries):
    for a,b,y in entries:
        for idx,dot in op[a][b]:
            vec[idx] += scale*y*dot


def skew(entries):
    return [(p-6,q-6,v) for p,q,v in entries if p>=6 and q>=6]


def certificate_matrices(record,alpha,beta):
    # R=0 exactly. The two superfluous maps AR and ART never enter.
    maps = {}
    for name in ("AH","AHT","AE","AET","Q","B","S","U","V"):
        spec=record["maps"][name]
        size=3 if name=="S" else 9
        assert spec["input_dimension"]==size and spec["output_dimension"]==9
        maps[name]=choi(spec["blocks"],size)
    den=record["gram_denominator"]**2
    assert den>0
    # Residual = target minus sum of maps. Bound every complex matrix unit.
    errors=[0]*9
    for label,a,b in product(("H","E"),R,R):
        coef = 1 if label=="H" else 1-2*alpha
        vec=[0]*81
        unit=[(a,b,1)]
        z=z_unit(a,b)
        sparse_add(vec,coef*den,z)
        through(vec,-1,maps["A"+label],unit)
        through(vec,-1,maps["A"+label+"T"],[(b,a,1)])
        through(vec,1,maps["Q"],z)
        through(vec,-1 if label=="H" else 1,maps["B"],z)
        through(vec,-1,maps["S"],skew(z))
        if label=="E":
            through(vec,1,maps["V"],unit)
        for idx,y in enumerate(vec):
            errors[idx//9]+=abs(y)
    # Fixed part. Each entry is a polynomial in the Schmidt amplitudes.
    poly=[[0]*81 for _ in MON]
    diag=[(i,i,N[i]) for i in R]
    sparse_add(poly[0],den,diag)
    for name in ("Q","B"):
        through(poly[0],-1,maps[name],diag)
    for name in ("V","U"):
        through(poly[0],-2,maps[name],ID)
    through(poly[0],-1,maps["S"],skew(diag))
    for k in range(4,10):
        i,j=MON[k]
        a,b=4*(i-1),4*(j-1)
        terms=[(a,b,1)] if a==b else [(a,b,1),(b,a,1)]
        z=[v for s,t,_ in terms for v in z_unit(s,t)]
        sparse_add(poly[k],-beta*den,z)
        for name in ("Q","B"):
            through(poly[k],1,maps[name],z)
        through(poly[k],1,maps["V"],terms)
        through(poly[k],-1,maps["S"],skew(z))
    # Phi_V(I) is the only new penalty in the kappa_2 proof.
    penalty=[0]*81
    through(penalty,1,maps["V"],ID)
    for v in poly+[penalty]:
        assert all(v[9*i+j]==v[9*j+i] for i,j in product(R,R))
    for i in R:
        scale=den*N[i]
        p=[F(mat[10*i],scale) for mat in poly]
        off=sum(abs(mat[9*i+j]) for mat in poly for j in R if j!=i)
        loss=sum(abs(y) for y in penalty[9*i:9*i+9])
        yield p,F(errors[i]+off,scale),F(loss,scale)


def affine_product(p,q):
    terms=[0]*10
    for i,j in product(range(4),repeat=2):
        terms[MON.index((min(i,j),max(i,j)))]+=p[i]*q[j]
    return terms


def multipliers(box):
    xl,xh,tl,th=box
    yl=max(tl,1-th*th)
    functions=[(-xl,1,0,0),(xh,-1,0,0),(-yl,0,1,0),(xh,0,-1,0),
               (-tl,0,0,1),(th,0,0,-1),(0,1,-1,0),(0,0,1,-1)]
    unit=(1,0,0,0)
    return [affine_product(unit,unit)]+[affine_product(unit,g) for g in functions]+[
        affine_product(g,h) for g,h in combinations_with_replacement(functions,2)]


def scalar_lower(r,i,p,basis):
    # Reconstruct a nonnegative decomposition and pay the l1 coefficient error.
    mu=F(r["mu"])
    den=r["weight_denominator"]
    gd=r["gram_denominator"]
    weights=r["scalar_weight_numerators"]
    coeff=r["sphere_numerators"][i]
    assert len(weights)==len(basis)==45 and den>0 and type(coeff) is int and coeff>=0
    remainder=p.copy()
    remainder[0]-=mu
    for k,value in enumerate((-2,0,0,0,1,1,1,0,0,0)):
        remainder[k]-=F(coeff*value,den)
    for row,term in zip(weights,basis):
        assert type(row[i]) is int and row[i]>=0
        for k,t in enumerate(term):
            remainder[k]-=F(row[i],den)*t
    g=r["scalar_gram_numerators"][i]
    assert len(g)==4 and all(len(v)==4 for v in g)
    assert all(type(y) is int for v in g for y in v)
    for col in zip(*g):
        for k,v in enumerate(affine_product(col,col)):
            remainder[k]-=F(v,gd*gd)
    return mu-sum(abs(y) for y in remainder)


def evaluate(group,record):
    beta=F(record["beta"])
    if group=="upper":
        alpha=F(2,3)
        assert beta==F(1,3)
        limit=F(3)
    else:
        alpha=F(1,2)
        box=tuple(map(F,record["box"]))
        xl,xh,tl,th=box
        assert 0<=xl<xh<=1 and 0<tl<th<=1
        basis=multipliers(box)
        limit=2*xh*xh+th*th
    s=(1+beta)/2
    assert 0<=alpha<=s<=1 and s*limit<=2
    debt=max(0,limit-2)
    rows=[]
    for i,(p,error,loss) in enumerate(certificate_matrices(record,alpha,beta)):
        if group=="upper":
            # Negative coefficient uses upper endpoint 1. Positive quadratic
            # coefficients use the lower endpoint (13/16)^2.
            assert p[1:4]==[0,0,0]
            lower=p[0]+sum(min(y,y*F(13,16)**2) for y in p[4:])
        else:
            lower=scalar_lower(record,i,p,basis)
        rows.append((lower-error-debt*loss,i,lower,error,debt*loss))
    return min(rows)


def boxes(group,data):
    if group=="upper":
        yield 0,data
        return
    records={r["id"]:r for r in data["records"]}
    assert len(records)==len(data["records"])
    if group=="dyadic":
        assert set(records)==set(range(6))
        for i,r in records.items():
            b=F(1,10*2**i)
            assert list(map(F,r["box"]))==[1-b*b/2,1,b/2,b]
            yield i,r
        return
    tree=data["tree"]
    h=F(13,16)
    assert 3*h*h<2
    stack=[("",(h,F(1),F(1,10),h))]
    visited=set()
    while stack:
        loc,box=stack.pop()
        assert loc not in visited
        visited.add(loc)
        node=tree[loc]
        if "certificate" in node:
            i=node["certificate"]
            r=records.pop(i)
            assert tuple(map(F,r["box"]))==box
            yield i,r
        elif "discard" in node:
            assert 2*box[1]**2+box[3]**2<2
        else:
            j={"x":0,"t":2}[node["split"]]
            midpoint=(box[j]+box[j+1])/2
            for side in (0,1):
                child=list(box)
                child[j+1-side]=midpoint
                stack.append((loc+str(side),tuple(child)))
    assert not records and visited==set(tree)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--data",type=Path,default=Path("data"))
    parser.add_argument("--download",action="store_true")
    args=parser.parse_args()
    print("Data revision",REV)
    for group,data in datasets(args.data,args.download):
        results=[(evaluate(group,r),k) for k,r in boxes(group,data)]
        assert len(results)=={"dyadic":6,"middle":119,"upper":1}[group]
        (margin,row,lower,error,cost),idx=min(results)
        assert margin==lower-error-cost
        print(group,len(results),"certificates. Limiting ID",idx,"row",row,flush=True)
        print(" lower",lower,"other error",error,"V debit",cost)
        print(" residual",margin,"floor in millionths",margin*10**6//1)
        assert margin>F(3,100000)
    print("PASS. 126 regions, 162 ordered matrix units per region, all nine rows.")
    print("The analytic small-t case is separate (Song, Zong and Yang, Lemma 3).")


if __name__=="__main__":
    main()
