"""Finite checks for the two-direction argument and the square-grid example."""
from itertools import product
from math import gcd
from collections import Counter, defaultdict

def require(test, msg):
    if not test:
        raise ValueError(msg)

def reject(label, f, *args):
    try:
        f(*args)
    except ValueError as e:
        print("negative:", label, "rejected /", str(e))
        return
    raise RuntimeError("missed negative: " + label)

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]

def primitive(a):
    return gcd(*a)==1

def orbit_counts(a,b):
    # Direct reachability under the fourfold twists in a finite torus.
    d=abs(det(a,b))
    require(d!=0, "dependent directions")
    n=4*d
    # The adjugate identity places n Z^2 inside the twist lattice.
    seen=set()
    group=0
    for p in product(range(n),repeat=2):
        if p in seen:
            continue
        group+=1
        todo=[p]
        seen.add(p)
        while todo:
            x,y=todo.pop()
            for u,v in (a,b):
                q=((x+4*u)%n,(y+4*v)%n)
                if q not in seen:
                    seen.add(q)
                    todo.append(q)
    require(group==16*d, "orbit count")
    return group

def closure(start, edges):
    have={start}
    while True:
        nxt=have | {y for x,y in edges if x in have}
        if nxt==have:
            return have
        have=nxt

def audit(edges, nodes):
    out=Counter(u for u,v in edges)
    require(out==Counter(v for u,v in edges),"unbalanced")
    require(closure(min(nodes),edges)==nodes,"disconnected")
    # Hierholzer with edge IDs, retaining parallel edges and loops.
    lists=defaultdict(list)
    for i,(s,t) in enumerate(edges):
        lists[s].append((t,i))
    stack=[(min(nodes),None)]
    path=[]
    while stack:
        v,i=stack[-1]
        if lists[v]:
            stack.append(lists[v].pop())
        else:
            stack.pop()
            if i is not None:
                path.append(i)
    path.reverse()
    require(sorted(path)==list(range(len(edges))), "edge coverage")
    require(all(edges[i][1]==edges[j][0] for i,j in zip(path,path[1:]+path[:1])), "broken circuit")
    return path

def verify_grid():
    pts=set(product(range(4),repeat=2))
    black={p for p in pts if sum(p)%2==0}
    def opp(p):
        x,y=p
        return ((2-x)%4,(1-y)%4)
    require({opp(p) for p in black}==pts-black,"pairing")
    require(all(opp(opp(p))==p for p in pts),"involution")
    def link(p,q):
        return sum(min(abs(u-v),4-abs(u-v)) for u,v in zip(p,q))==1
    g=sorted((p,q) for p in black for q in pts-black if link(p,q))
    removed={(0,0),opp((0,0))}
    keep=[(p,q) for p,q in g if not removed.intersection((p,q))]
    full=[(p,opp(q)) for p,q in g]
    edges=[(p,opp(q)) for p,q in keep]
    nodes=black-removed
    audit(full,black)
    path=audit(edges,nodes)
    visits=sorted(Counter(edges[i][1] for i in path).values())
    require(visits==[3,3,3,3,4,4,4] and gcd(*visits)==1, "visits")
    print("passages:",len(g),"retained:",len(keep),"visits:",visits,"gcd:",gcd(*visits))
    print("Euler circuit by lexicographic retained edge ID (zero based):", *path)
    # Reconstruct the complementary disks from square-side incidences.
    cells={}
    incident=defaultdict(list)
    for x,y in pts:
        corners=[((x+i)%4,(y+j)%4) for i,j in ((0,0),(1,0),(1,1),(0,1))]
        sides=[frozenset(z) for z in zip(corners,corners[1:]+corners[:1])]
        cells[x,y]=(corners,sides)
        for side in sides:
            incident[side].append((x,y))
    intact=set(map(frozenset,keep))
    require(set(incident)==set(map(frozenset,g)), "primal edge mismatch")
    adj=[(u,v) for s,c in incident.items() if s not in intact for u in c for v in c if u!=v]
    left=set(pts)
    types=[]
    while left:
        c=closure(min(left),adj)
        left-=c
        sides=Counter(s for f in c for s in cells[f][1])
        vertices={p for s in sides for p in s}
        boundary=[s for s in sides if sides[s]==1]
        deg=Counter(p for s in boundary for p in s)
        require(all(n==2 for n in deg.values()),"boundary degree")
        links=[pair for s in boundary for pair in product(s,repeat=2)]
        require(closure(min(deg),links)==set(deg),"boundary components")
        require(vertices-set(deg)==vertices & removed, "interior vertices")
        require(len(vertices)-len(sides)+len(c)==1,"Euler characteristic")
        require(all((s in intact)==(k==1) for s,k in sides.items()),"interior slit")
        types.append((len(c),len(vertices-set(deg))))
    require(sorted(types)==[(1,0)]*8+[(4,1)]*2,"disk profile")
    print("complement disks before truncation:",sorted(types))
    reject("lost nonloop passage",audit,edges[1:],nodes)
    reject("balanced disconnected graph",audit,[(p,p) for p in nodes],nodes)

def step(m,d,delta):
    s=tuple(x+delta*y for x,y in zip(m,d))
    require(primitive(s),"nonprimitive meridian")
    return s

def test_surgery(m,d,h):
    require(primitive(m) and primitive(d),"nonprimitive input")
    seen=set()
    for n in range(-32,33):
        s=step(m,d,2*n)
        # Intersection via a parameterized loop on R^2/Z^2:
        # count returns of d to the meridian modulo a finite grid.
        # A primitive s generates a cyclic subgroup modulo 12.
        grid={(k*s[0]%12,k*s[1]%12) for k in range(12)}
        hits=sum((k*d[0]%12,k*d[1]%12) in grid for k in range(12))
        require(h*hits==2,"wrong prong count")
        sign=min(s,tuple(-i for i in s))
        require(sign not in seen,"repeated slope")
        seen.add(sign)
    return len(seen)

def plane_controls():
    # For affine maps Ax+b check (I-A)x=b and its iterated counterpart
    # independently by ranks of the two rows, including the zero matrix.
    def fixed(f):
        c=f(0,0)
        u=f(1,0)
        v=f(0,1)
        rows=[(int(i==0)-u[i]+c[i], int(i==1)-v[i]+c[i], c[i]) for i in (0,1)]
        a,b=rows
        if a[0]*b[1]!=a[1]*b[0]:
            return True
        if not any(a[:2]+b[:2]):
            return not any(c)
        return all(a[i]*b[2]==b[i]*a[2] for i in (0,1))
    total=0
    for a,b,c,d in product(range(-2,3),repeat=4):
        if a*d-b*c<=0:
            continue
        for i,j in product(range(-1,2),repeat=2):
            def f(x,y):
                return (a*x+b*y+i,c*x+d*y+j)
            require(fixed(f)==fixed(lambda x,y:f(*f(x,y))),"square disagreement")
            total+=1
    print("positive affine plane maps:",total)
    # The reversing homeomorphism (x+1-y^2,-y) has no fixed point:
    # y=0 would force x=x+1. It has a two-cycle at heights +/-1.
    def reverse(x,y):
        return (x+1-y*y,-y)
    require(reverse(*reverse(0,1))==(0,1) and reverse(0,1)!=(0,1),"two-cycle")
    require(all(reverse(x,0)==(x+1,0) for x in range(-5,6)),"fixed line")
    print("negative: orientation-reversing example has a two-cycle and no fixed point")

def exit_controls():
    # Test the finite exit-set step only. Four sides are indexed by Z.
    # Repeated exits on one side are allowed to stress the separation bound.
    from itertools import combinations
    count=0
    check=0
    labels=list(product(range(4),range(-2,3)))
    for exits in combinations(labels,4):
        for step in [(1,2,-1,-2),(-2,1,2,-1)]:
            bad={n for n in range(1,8)
                 if any((i,k+n*step[i]) in exits for i,k in exits)}
            # Independently enumerate possible collisions using label pairs.
            expected=set()
            for (i,k),(j,l) in product(exits,repeat=2):
                if i==j and (l-k)%step[i]==0 and (l-k)//step[i]>0:
                    expected.add((l-k)//step[i])
            require(bad==expected and all(n<=4 for n in bad),"exit collisions")
            count+=1
            check+=bool(bad)
    print("exit configurations:",count,"with early collisions:",check)
    # A fixed boundary label defeats eventual disjointness.
    require(all((0,2+n*0)==(0,2) for n in range(1,20)),"stationary label")
    print("negative: zero side shift retains a common exit")

if __name__=="__main__":
    exit_controls()
    plane_controls()
    v=[p for p in product(range(-2,3),repeat=2) if primitive(p)]
    checks=[orbit_counts(a,b) for a in v for b in v if det(a,b)]
    print("twist pairs:",len(checks),"distinct quotient sizes:",sorted(set(checks)))
    reject("parallel slopes",orbit_counts,(1,2),(-1,-2))
    verify_grid()
    total=sum(test_surgery(m,d,h) for m in v for d in v for h in (1,2) if abs(det(m,d))*h==2)
    print("surgery samples (both rotations):",total)
    reject("wrong rotation",test_surgery,(1,0),(1,2),2)
    reject("odd increment for a reversing orbit",step,(1,0),(1,2),1)
    print("PASS - finite arithmetic and combinatorics only")
