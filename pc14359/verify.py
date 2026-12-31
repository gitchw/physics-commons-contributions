"""Run with python -B verify.py [base.zip dual.zip [tab_twist.tex]]. Only reads data."""
from geometry import geometry, audit_table
import sys
import re
import json
import hashlib
import zipfile
from fractions import Fraction as F
from eight import (check_eight, need, proposal, lift, check_piece, E, Y, Q, STEPS)

# Coarsened inputs from Sonny, 10.5281/zenodo.24593127, item_num as key.
# K, integer floors of (u,w,T) times 10^12, cosine intervals times 10^11,
# enclosing positive rotation numbers times 10^9 (chosen here).
ROWS = {
    1: (3, (347116888118,532724945388,6325913982926),
        ((99859998208,99859998210),(-29759666752,-29759666750)), None),
    5: (8, (464445172818,396060014652,14894305175042),
        ((54105288319,54105288404),(-99869920806,-99869920721)),
        ((159012938,159012940),(491881303,491881308))),
    6: (14, (439165917887,452967643191,28669270915014),
        ((84890536521,84890571164),(77668184629,77668219273)),
        ((88630979,88631085),(108450566,108450656))),
    7: (12, (405915567135,230163125980,13867123435830),
        ((99994048820,99994049064),(-72347594060,-72347593816)),
        ((1736319,1736358),(378728363,378728366))),
    4: (33, (184278499157,587188172192,63534353340500),
        ((97921336199,97921336201),(65112618045,65112618047)),
        ((32507414,32507416),(137148430,137148432))),
    20: (24, (230256723920,569654502922,46066899705546),
         ((-18820633178,-18377298196),(-25080862860,-24637527878)),
         ((279415563,280133685),(289619785,290348245))),
    22: (24, (423262782675,566236405917,73740125283855),
         ((98349342127,98349468083),(40873412186,40873538143)),
         ((28956512,28957622),(182984949,182985170))),
    46: (8, (354551422883,586348907873,13421069822672),
         ((69712446307,69712450588),(6501263561,6501267843)),
         ((127231234,127231245),(239645607,239645616))),
    45: (7, (669158877559,793482236661,12620470039092),
         ((-70492859888,-70492478971),(-83890280272,-83889899355)),
         ((374509633,374510490),(408400105,408401221))),
}
# M^2 * minimum distance >= 1
M = {1:2, 5:4, 6:5, 7:12, 4:10, 20:6, 22:2, 46:4, 45:5}
# Additional tightened cosine boxes from Sonny 24634224 (Hristov 9).
H9COS = [(-18591233864,-18591022845),(-24867138212,-24866927193)]
H9TURNS = [(279761681,279762024),(289996612,289996960)]
DIGESTS = ["2a22912a12f38541daf3d56bdfce6cd6c6549768430132ed5274ba30512e0ea2",
           "9b8bafd7ac280acfb717a4d96e7176d3007d4d77838cd36f2aac56773e4b7e90"]


def source(path, name, digest):
    with open(path, "rb") as f:
        need(hashlib.sha256(f.read()).hexdigest()==digest,"archive digest")
        with zipfile.ZipFile(f) as z:
            data = json.loads(z.read(name),parse_float=F)
            return {x["item_num"]:x for x in data["orbits"]}


def bounds(text):
    pairs = re.findall(r"\[(-?\d+\.\d+) \+/- ([\d.e+-]+)\]",text)
    need(len(pairs)==2,"endpoint format")
    return F(pairs[0][0])-F(pairs[0][1]), F(pairs[1][0])+F(pairs[1][1])


def positive(x):
    def dyad(v):
        return int(v[0])*F(2)**v[1]
    need(dyad(x["mid"])>dyad(x["rad"])>=0,"positive determinant")


def audit(paths):
    a = source(paths[0],"gcy-3body-orbits-v1/data/three_body_arb_certificates.json",DIGESTS[0])
    b = source(paths[1],"gcy-p75-3body-dual-kam-v1/data/dual_kam_9_orbits_cert.json",DIGESTS[1])
    for n,(K,uvw,cs,_) in ROWS.items():
        x,y = a[n],b[n]
        mass = {45:"31/16",46:"97/80"}.get(n,"1")
        need(x["slug"]==y["slug"] and y["returns_K"]==K and x["m3"]==y["m3"]==mass,"id")
        need(x["krawczyk_certified"] and x["inside_published_box"] and x["collision_free"]
             and x["collision_clearance_lower"]>F(1,M[n]**2) and x["stability"]["verdict"]=="stable",
             "archive hypotheses")
        for k,integer in zip(("vx_certified","vy_certified","T_certified"),uvw):
            l,h = bounds(x[k])
            need(integer<l*10**12<=h*10**12<integer+1,"orbit window")
        for k,(lo,hi) in zip(("c1","c2"),cs):
            l,h = bounds(x["stability"][k])
            need(lo<l*10**11<=h*10**11<hi,"cosine window")
        if n==20:
            for (lo,hi),cell in zip(H9COS,y["darboux_arb"]["cosines"],strict=True):
                l,h=bounds(cell)
                need(lo<l*10**11<=h*10**11<hi,"supplement cosine window")
        if n in (4,7):
            for key in ("darboux_arb","whittaker_arb"):
                positive(y[key]["det_re"])
    print("Archive comparison passed (recorded inputs only, no external programs run).")


def atan_sum(d):
    return sum(F((-1)**k,(2*k+1)*d**(2*k+1)) for k in range(24))


# Machin formula and first omitted term. 22 even powers suffice for cos.
PI = F(3141592653589793238462643383279,10**30)
need(abs(16*atan_sum(5)-4*atan_sum(239)-PI)+F(20,49*5**49)<F(1,10**30),"pi")


def cosine(t):
    z = 2*PI*t
    a = s = F(1)
    for j in range(1,23):
        a *= -z*z/((2*j)*(2*j-1))
        s += a
    need(abs(a*z*z/(45*46))<F(1,10**32),"cosine tail")
    return s


def turns_check(cs,ts):
    for (a,b),(l,h) in zip(cs,ts):
        need(0<l<h<F(1,2) and cosine(h)+F(2,10**30)<a<=b<cosine(l)-F(2,10**30),
             "turn interval")


def finite_gap(ts,D):
    (a,b),(c,d) = ts
    lower = 10**9
    for i in range(D+1):
        for j in range(i-D,D-i+1):
            if not (i or j):
                continue
            x = i*(a+b)+j*(c+d)
            rad = i*(b-a)+abs(j)*(d-c)
            lower = min(lower, abs((x+10**9)%(2*10**9)-10**9)-rad)
    need(lower>=2*10**3,"resonance")  # at least 10^-6 turns
    return lower


DUAL = [(828354973,1281639725,3828794733),
        (-4835449505,-7481459490,-22350253454),
        (1120412426,1733514158,5178732953)]
TURNS = [(F(c-200,10**18),F(c+200,10**18))
         for c in (216348754834125020,334737120784688563)]


def high_gap(rows):
    (a,b,c),(d,e,f),(g,h,i) = rows
    need(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)!=0,"dependent rows")
    for a,b,q in rows:
        err = max(abs(q*t-p) for p,box in zip((a,b),TURNS) for t in box)
        need(50000*err+F(abs(q),10**11)<1,"dual margin")


def catalog():
    for n,(K,(u,w,T),cs,ts) in ROWS.items():
        need(0<u<10**12-1 and 2*10**11<w<10**12-1 and 10**12<T<8*10**13-1,"size")
        (a,b),(c,d) = cs
        need(min(a,c)>-99999000000 and max(b,d)<99999000000
             and min(abs(a-d),abs(c-b))>10**9 and (d<a or b<c),"separation")
        if n==1:
            continue
        turns_check([[F(x,10**11) for x in row] for row in cs],
                    [[F(x,10**9) for x in row] for row in ts])
        D = 4 if n==20 else 64
        gap = finite_gap(ts,D)
        L = T//10**12+1
        exponent = 50+70*M[n]*L
        print(f"Item {n:2}, K={K:2}, D={D:2}, log10(H)={exponent}: turns >= {gap}/2000000000.")


def reject(fn,*args):
    try:
        fn(*args)
    except ArithmeticError:
        return
    raise RuntimeError("failed to reject negative control")


def h9_supplement():
    turns_check([[F(x,10**11) for x in row] for row in H9COS],
                [[F(x,10**9) for x in row] for row in H9TURNS])
    gap = finite_gap(H9TURNS,64)
    print(f"Item 20 with supplemental linear data: D=64, turns >= {gap}/2000000000.")


def controls():
    x,v = lift(Y,E)
    h = Y[4]/STEPS
    X,U = proposal(*[[(a*Q).__floor__() for a in z] for z in (x,v)],h)
    check_piece(X,U,h,10**61)
    U[0,1][1] += Q//1000
    reject(check_piece,X,U,h,10**61)
    reject(high_gap,[DUAL[0],DUAL[0],DUAL[2]])
    reject(high_gap,[(1,0,0)]+DUAL[1:])
    reject(finite_gap,[(1,1),(1,1)],4)
    reject(positive,{"mid":["1",0],"rad":["1",0]})
    print("Rejected corrupted force, dependent rows, bad approximation, resonance, zero twist.")


if __name__=="__main__":
    need(len(sys.argv) in (1,3,4),"expected zero, two or three inputs")
    if len(sys.argv)>=3:
        audit(sys.argv[1:])
    if len(sys.argv)==4:
        audit_table(sys.argv[3])
    catalog()
    h9_supplement()
    geometry()
    controls()
    turns_check(check_eight(),TURNS)
    high_gap(DUAL)
    need(1024*50000*64*10**36*10**11<=10**57,"radius")
    need(500**49999>1024*10**130000,"example")
    print("Eight: D=50000, distance > 1e-11 turns. Arithmetic checks passed.")
