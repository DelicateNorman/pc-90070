"""Verify the exact PC-90070 data and emit the factor used by both searches."""
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
import json
from itertools import combinations
from collections import Counter

ROOT=Path(__file__).resolve().parent
RUN=ROOT/"run"
URL="https://raw.githubusercontent.com/hongyehu/AgentQED/9b904f7cbbcc7733502c8e97a350c23fd4544800/"
P=91

def demand(ok,msg):
    if not ok:raise ValueError(msg)

def read(name,rel,pin):
    f=RUN/name
    if f.exists():s=f.read_bytes()
    else:
        with urlopen(URL+rel,timeout=45) as r:s=r.read()
    demand(sha256(s).hexdigest()==pin,name+" digest")
    if not f.exists():f.write_bytes(s)
    return json.loads(s)

def bits(xs):
    return sum(1<<x for x in xs)

def null(rows,n):
    # Reduce at least significant bits, then back-substitute.
    piv={}
    for b in rows:
        while b:
            j=(b&-b).bit_length()-1
            if j not in piv:
                piv[j]=b
                break
            b^=piv[j]
    k=[]
    for j in range(n):
        if j in piv:continue
        x=1<<j
        for h in sorted(piv,reverse=True):
            if (x&piv[h]).bit_count()%2:x|=1<<h
        k.append(x)
    return k

def transpose(q):
    k,t=divmod(q,P)
    w,h=(7,0) if k<49 else (3,49)
    i,j=divmod(k-h,w)
    return (h+w*j+i)*P+t

def rank(rows):
    p={}
    for x in rows:
        while x:
            h=x.bit_length()
            if h in p:x^=p[h]
            else:
                p[h]=x
                break
    return len(p)

def literal(hx):
    # Incident shifts for the column-zero U cells, in check (r,0,0).
    entries=[]
    for r in range(3):
        first=hx[(7*r)*P]
        row=[sorted(q%P for q in first if q//P==i*7) for i in range(7)]
        for i,offsets in enumerate(row):
            demand(len(offsets)==(1 if i==r else 2),"factor degree")
        entries.append(row)
    def make(r,j,t):
        a=[(7*i+j)*P+(t+d)%P for i in range(7) for d in entries[r][i]]
        a.extend((49+3*r+k)*P+(t-d)%P for k in range(3) for d in entries[k][j])
        return tuple(sorted(a))
    predicted=[make(r,j,t) for r in range(3) for j in range(7) for t in range(P)]
    demand(sorted(predicted)==sorted(hx),"mismatched rows")
    return entries

def triple(A):
    # Direct binary restriction of the V map to three output cells.
    rows=[[bits(P*i+(t-d)%P for i in range(3) for d in A[i][j])
           for t in range(P)] for j in range(7)]
    demand(not null(sum(rows,[]),273),"nontrivial V kernel")
    counts=Counter()
    for J in combinations(range(7),3):
        checks=[b for j in J for b in rows[j]]
        K=null(checks,273)
        demand(len(K)<=5,"triple nullity")
        T=[0]
        for g in K:T+=[x^g for x in T]
        if K:
            demand(min(x.bit_count() for x in T[1:])==91,"triple minimum")
            demand(all((v&h).bit_count()%2==0 for v in K for h in checks),"bad basis")
        counts[len(K)]+=1
    print("V triple nullities 0..5:",[counts[i] for i in range(6)])

def main():
    RUN.mkdir(exist_ok=True)
    raw=read("code12.json","codes/open/code12.json","474bd337a168a54dd9e60c25e9e46d93d81dc1a74e0776c7813df3dd04a82c25")
    record=read("result12.json","results/code12.json","c59b5ea8ad37095ac4a8895f5ec31666fffcaa891a784c16522f259c7e6af5ba")
    demand(raw["n"]==5278 and record["witness"]["sector"]=="Z","instance")
    tx=[transpose(q) for q in range(5278)]
    demand(all(0<=x<5278 and tx[x]==q for q,x in enumerate(tx)),"transposition")
    HX,HZ=([tuple(sorted(r)) for r in raw[h]] for h in ("hx","hz"))
    demand(sorted(tuple(sorted(tx[x] for x in r)) for r in HX)==sorted(HZ),"sector map")
    A=literal(HX)
    triple(A)
    for H in (HX,HZ):
        demand(len(set(H))==len(H)==1911 and all(len(set(e))==len(e) for e in H),"checks")
        demand(Counter(map(len,H))=={18:819,19:1092},"weights")
        demand(min((a^b).bit_count() for a,b in combinations(map(bits,H),2))>=32,"two rows")
    X,Z=[list(map(bits,h)) for h in (HX,HZ)]
    demand(rank(X)==rank(Z)==1911,"rank")
    demand(all((x&z).bit_count()%2==0 for x in X for z in Z),"CSS")
    support=record["witness"]["support"]
    demand(len(set(support))==len(support)==58 and min(support)>=0 and max(support)<5278,"support")
    for label,w,checks,stabs in (("Z",support,X,Z),("X",list(map(transpose,support)),Z,X)):
        v=bits(w)
        demand(all((v&h).bit_count()%2==0 for h in checks),"syndrome")
        demand(rank(stabs+[v])==1912,"not logical")
        print(label,"58: zero syndrome; rank 1911 -> 1912")
    with (RUN/"factor.txt").open("w") as out:
        for a in A:
            for c in a:print(len(c),*c,file=out)
    print("Full row comparison, CSS and pair bounds passed")

if __name__=="__main__":
    main()
