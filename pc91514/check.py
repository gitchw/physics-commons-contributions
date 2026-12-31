"""Independent small examples for the weak lifting theorem. Python standard library."""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def measure(points, incidence=False):
    # Clear all denominators. Recover complete support planes, including coplanar faces.
    d = lcm(*(v.denominator for p in points for v in p))
    p = [tuple(int(v*d) for v in q) for q in points]
    ids = range(len(p))
    require(len(set(p)) == len(p), "duplicate label")
    faces = set()
    for i, j, k in combinations(ids, 3):
        n = cross(sub(p[j], p[i]), sub(p[k], p[i]))
        if not any(n):
            continue
        vals = [dot(n, sub(x, p[i])) for x in p]
        if min(vals) == 0 < max(vals) or min(vals) < 0 == max(vals):
            faces.add(tuple(i for i in ids if not vals[i]))
    # The examples have only extreme labels. Check by incidence, then fan each face.
    for i in ids:
        common = set(ids)
        for f in faces:
            if i in f:
                common.intersection_update(f)
        require(common == {i}, "flat hull or nonextreme label")
    edges = set()
    for f1, f2 in combinations(faces, 2):
        e = set(f1).intersection(f2)
        if len(e) >= 2:
            require(len(e) == 2, "bad edge")
            edges.add(tuple(sorted(e)))
    require(len(p)+len(faces) == len(edges)+2, "Euler")
    if incidence:
        return sorted(faces),edges
    tris = []
    for f in faces:
        bd = [(i,j) for i,j in edges if i in f and j in f]
        require(len(bd) == len(f), "facet")
        tris += [(f[0], i, j) for i,j in bd if f[0] not in (i,j)]
    require(len(tris) == 2*len(p)-4, "triangulation")
    results = set()
    for o in p:
        w = 0
        m = [0]*3
        for i, j, k in tris:
            a, b, c = p[i], p[j], p[k]
            v = abs(dot(sub(a,o), cross(sub(b,o),sub(c,o))))
            w += v
            for z in range(3):
                m[z] += v*(o[z]+a[z]+b[z]+c[z])
        require(w > 0, "zero volume")
        results.add((Q(w,d**3),tuple(Q(x,d**4) for x in m)))
    require(len(results) == 1, "inconsistent cone sums")
    w,m = results.pop()
    return w, m, tuple(x/(4*w) for x in m)


def base(h):
    # Root, two arms, and one point projecting inside the polygon.
    x, y = Q(1), Q(0)
    p = [(x,y,0)]
    for t,z in zip((78,40,45,42,38,42), (0,0,14,0,68,0)):
        t = Q(t,100)
        x, y = (x-t*y)/(1+t*t), (y+t*x)/(1+t*t)
        p.extend([(x,y,Q(z,100)),(x,-y,Q(z,100))])
    return p+[(x+Q(3,1000),0,h)]


def margins(p,g,s):
    return [max(dot(sub(v,g)[:2],sub(w,v)[:2]) +
                s*s*(v[2]-g[2])*(w[2]-v[2]) for w in p if w != v) for v in p]


def zero():
    a,b = Q(94,100),Q(96,100)
    u,v = (measure(base(h))[1][0] for h in (a,b))
    require(u>0>v, "bracket")
    h = a+(b-a)*u/(u-v)
    require(measure(base(h))[1][0] == 0, "interpolation")
    return h

def require_strict(p):
    # Once the footprint is strict we also check the same exits up to s = 1/100.
    _,_,g = measure(p)
    for i,v in enumerate(p):
        rows = []
        for w in p:
            if v != w:
                a = dot(sub(v,g)[:2],sub(w,v)[:2])
                rows.append((a, a + Q(1,10000)*(v[2]-g[2])*(w[2]-v[2])))
        if i == 0:
            require(max(map(max,rows)) < 0, "root")
        else:
            require(max(map(min,rows)) > Q(1,25000), "strict margin")


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(k,a):
    return tuple(k*x for x in a)


def det(a,b):
    return a[0]*b[1]-a[1]*b[0]


def centroid(p,f,edges):
    a = f[0]
    vv = []
    for i,j in edges:
        if a not in (i,j) and i in f and j in f:
            u,v,w = p[a],p[i],p[j]
            z = cross(sub(v,u),sub(w,u))
            # Parallel area vectors have the same first nonzero coordinate index.
            k = next(x for x in z if x != 0)
            vv.append((abs(k),add(u,add(v,w))))
    return tuple(sum(k*q[i] for k,q in vv)/(3*sum(k for k,q in vv)) for i in range(3))


def sectors(p):
    faces,edges = measure(p,True)
    cs = {f:centroid(p,f,edges) for f in faces}
    def emit(a,b):
        if det(a,b) > 0:
            yield a,b
        if det(a,b) < 0:
            yield b,a
    def good(a):
        return {i for i,q in enumerate(p) if dot(a,sub(q[:2],a)) > 0}
    for i,j in sorted(edges):
        f,h = [f for f in faces if i in f and j in f]
        if len(f) != 3 or len(h) != 3:
            continue
        for t in (Q(1,30),Q(1,2),Q(29,30)):
            a = add(scale(t,p[i]),scale(1-t,p[j]))[:2]
            if good(a):
                yield from emit(add(a,scale(3,cs[f][:2])),add(a,scale(3,cs[h][:2])))
    for f,c in cs.items():
        if len(f) != 3:
            continue
        a = [add(scale(Q(29,30),p[i][:2]),scale(Q(1,30),c[:2])) for i in f]
        for x,y in combinations(a,2):
            if good(x) & good(y):
                yield from emit(add(x,scale(3,c[:2])),add(y,scale(3,c[:2])))


def covers(secs):
    return bool(secs) and all(any(det(x,a)>0 and det(a,y)>0 for x,y in secs)
                              for pair in secs for a in pair)


def main():
    require_strict(base(Q(1)))
    print("PASS 14 vertices, 0 < vertical scale <= 1/100, strict exits > 1/25000")
    h = zero()
    p = base(h)
    _,_,g = measure(p)
    require(g[:2] == (0,0), "projected centroid")
    planar = margins(p,g,0)
    require(planar[0] < 0 and planar[1:13] == [0]*12 and planar[13] > 0, "weak")
    for i in range(1,13):
        parent = i-2 if i > 2 else 0
        tight = [j for j,v in enumerate(p)
                 if dot(p[i][:2],sub(v[:2],p[i][:2])) == 0]
        require(tight == [parent,i], "tangent face")
    ss = list(sectors(p))
    require(covers(ss), "direction gap")
    print("PASS",len(ss),"open sectors from triangular facets cover the circle")
    half = [(a,b) for a,b in ss if a[0]>0 and b[0]>0]
    require(half and not covers(half), "bad sector control")
    print("REJECT directions limited to one open half-plane")
    print("PASS weak lift height", h)
    print("PASS projected centroid (0,0), 12 zero maximal derivatives in dot units")
    trial = margins(p,g,Q(1,100))
    ids = [i for i,v in enumerate(trial) if v < 0]
    require(ids == [0,7,8,9,10,11,12], "uncorrected compression")
    print("NEGATIVE direct compression at 1/100 gives unstable labels", ids)
    x,_,_ = p[-1]
    new = (x+Q(1,1000),0,h+Q(1,50))
    require_strict(p+[new])
    print("PASS 15 vertices after adding one point, same scale interval and strict bound")
    for name,points,expected in [
        ("omitted point",p,"strict margin"),
        ("misplaced point",p+[(x+Q(9,100),0,h+Q(1,50))],"strict margin"),
        ("duplicate",p+[p[-1]],"duplicate label"),
        ("flattened",[(a,b,0) for a,b,_ in p],"flat hull or nonextreme label"),
    ]:
        try:
            require_strict(points)
        except ValueError as ex:
            require(str(ex) == expected, "wrong rejection")
            print("REJECT",name,"-",str(ex))
        else:
            raise ValueError("mutation accepted")
    delta = Q(1001,10**7)
    require(delta**2/40 > Q(1,4*10**9), "cut conversion")
    print("PASS arithmetic only, delta^2/40 =",delta**2/40)


if __name__ == "__main__":
    main()
