# Licensed under the Apache License, Version 2.0.
# Original circuit builder: Syed Asad Ali (DQI decoder generator, v12 and later). Decoder lineage: maoxin123 M15/M28,
# Vladislav Lavrentev, Atakan Aldemir V5 (f05f4d57: six-direction cache, x^64 coordinate change).
# One square, two XOR networks + the four-sign phase rewrite: Atakan Aldemir, "QCC: One Square, Two XOR Networks" V2
# (public Kaggle notebook, Dec 27 2026, Apache-2.0; cells 3-18 ported unchanged in behaviour, prints sent to stderr).
# Register placement follows Mingkang Yan's beam layout ("Fewer gates, same failed shot").
# Conditional phase offset: Areeb Ali, "QAI | Hidden Costs of Quantum Circuits | 33.98255" (Dec 27 2026, Apache-2.0;
# his rebuild64 cell ported without the zip handling).
"""The one-square dqi chain: f05f4d57 -> f0f5cfb6 -> 14a1e38b (Atakan Aldemir V2) -> 8c412818 (Areeb Ali).

1. ``make_boundary``: replace the six squarings (x -> x^64) with one squaring (k = 1). The syndrome side and the mask
   side get separate XOR networks (15 row additions each, found by a width-36 beam), and the surviving permutations
   go into the register declarations: 304,521 -> 63,525 boundary instructions, every Toffoli unchanged.
2. ``makepatch`` + ``splice``: in one 12-wire window, four of six measured-out signs are corrected while their data is
   still live; the other cases share two conditional CCZs. Paid cost there 3 -> 1.5 per execution; static 317,265 ->
   317,264.
3. ``areeb``: a conditional Z/CZ phase offset applied while the last temporary wire is live makes the four branch
   costs 0, 1, 2, 1 instead of 0, 2, 2, 2 (mean 1.5 -> 1.0, about -0.5 Toffoli per shot).

All steps stream the ~1 GB KMB file and only rewrite authenticated byte ranges. Every patch is replayed on all 64
inputs x 64 measurement outcomes (phase, live wires, classical bits, scratch). HMR + classically conditioned Z/CZ/CCZ
only: nothing is reset without being uncomputed.
"""
import hashlib
import itertools
import struct
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np

V5_SHA = 'f05f4d5712275940c3d210d0dff3dfe93e18373d0a529f101f973cc1debdf1bd'
BOUNDARY_SHA = 'f0f5cfb6dcb8482ab578aa5d96c34bc1574346e554d7d6b430f043cc73ed7468'
SQUARE_SHA = '14a1e38bfd50f7a4811ba277e61e4e604234504aa2fbf2d8ebe1d3aa17d02b3b'
AREEB_SHA = '8c4128187f6f67f99f3fa631c19597c179ace9817f24e65afced15d5511d8df3'


def filehash(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def _log(*a):
    print(*a, file=sys.stderr, flush=True)


I = tuple(1<<k for k in range(12))
def square(x):
    y=0
    for i in range(12):
        if x>>i&1: y ^= 1<<(2*i)
    for i in range(22,11,-1):
        if y>>i&1: y ^= 0x1053<<(i-12)
    return y
def transpose(A):
    return tuple(sum(((x>>k)&1)<<j for j,x in enumerate(A)) for k in range(12))
powers=[I]
for i in range(12):
    powers.append(tuple(map(square,powers[-1])))
assert powers[12]==I and powers[6]==(1,198,267,686,1397,1167,395,68,621,1952,774,3304)


def basis_plan(rows, width):
    # Undo XORs down to any permutation matrix. A surviving permutation goes into the register declaration.
    pool={tuple(sorted(rows)):(tuple(rows),())}
    for _ in range(65):
        cand={}
        for A,path in pool.values():
            weights=[x.bit_count() for x in A]
            if sum(weights)==12: return tuple(v.bit_length()-1 for v in A),path[::-1]
            for j,v in enumerate(A):
                if weights[j] == 1: continue
                for i,u in enumerate(A):
                    if i==j or (u^v).bit_count()>weights[j]:continue
                    B=A[:j]+(u^v,)+A[j+1:]
                    key=tuple(sorted(B))
                    if key not in cand: cand[key]=(B,path+((i,j),))
        def priority(k):
            w=[x.bit_count() for x in k]
            return sum(w),max(w),-w.count(1),k
        pool={k:cand[k] for k in sorted(cand,key=priority)[:width]}
    raise RuntimeError("Increase the search width")
def replay(plan):
    perm,gates=plan
    r=[1<<k for k in perm]
    for a,b in gates:r[b]^=r[a]
    return tuple(r)


def make_boundary(src, dst, k, plan_s, plan_m):
    assert filehash(src)=='f05f4d5712275940c3d210d0dff3dfe93e18373d0a529f101f973cc1debdf1bd'
    ps,sg=plan_s
    pm,mg=plan_m
    assert replay(plan_s)==transpose(powers[k]) and replay(plan_m)==powers[12-k]
    n=4095
    def lane(p):return tuple(p.index(j) for j in range(12))
    jump=1<<k
    # Logical S bits share their entry and exit placement. E words also move around the ring.
    smap=[12*j+i for j in range(70) for i in lane(ps)]
    emap=[12*(j*jump%n)+i for j in range(n) for i in lane(pm)]
    assert sorted(smap)==list(range(840)) and sorted(emap)==list(range(49140))
    def encode(v): return struct.pack('<%dI'%len(v),*v)
    with src.open('rb') as f, dst.open('xb') as out:
        head=bytearray(f.read(104))
        sizes=list(struct.unpack_from('<4I9Q',head,16))
        assert sizes[:6]==[2,900,106024,4165,165596966,317265]
        for prefix,entries,mapping,bit in [('S',70,smap,1<<31),('E',4095,emap,0)]:
            for r in range(entries):
                tag,size=struct.unpack('<QQ',f.read(16))
                name=(prefix+str(r)).encode()
                assert tag==0 and size==56+len(name)
                record=f.read(size)
                assert record[:8]==struct.pack('<II',len(name),12) and record[8:-48]==name
                pos=r*12
                assert record[-48:]==encode(list(range(bit+pos,bit+pos+12)))
                head.extend(struct.pack('<QQ',tag,size)+record[:-48]+encode([bit+i for i in mapping[pos:pos+12]]))
        q=[[12*r+gate[i] for r in range(70) for gate in sg] for i in (0,1)]
        # BIT_XOR stores the destination first. Quantum CX stores the control first.
        b=[[12*r+gate[i] for r in range(n) for gate in mg] for i in (1,0)]
        l,r=len(q[0]),len(b[0])
        # column: (number trimmed at entry, number trimmed at exit, new entry, new exit)
        spec={1:(301161,3360,b'\x21'*l+b'\xc2'*r,b'\x21'*l)}
        for i in range(2):
            spec[5+i]=(3360,3360,encode(q[i]),encode(q[i][::-1]))
            spec[8+i]=(297801,0,encode(b[i]),b'')
        for column,field in [(1,4),(5,6),(8,8),(9,9)]:
            a,z,u,v=spec[column]
            sizes[field]+=(len(u)+len(v))//(1 if column==1 else 4)-a-z
        struct.pack_into('<4I9Q',head,16,*sizes)
        out.write(head)
        interior=hashlib.sha256()
        for c in range(1,12):
            tag,length=struct.unpack('<QQ',f.read(16))
            assert tag==c
            a,z,u,v=spec.get(c,(0,0,b'',b''))
            width=1 if c==1 else 4
            remaining=length-width*(a+z)
            assert remaining>=0
            out.write(struct.pack('<QQ',c,remaining+len(u)+len(v)))
            out.write(u)
            f.seek(a*width,1)
            while remaining:
                data=f.read(min(remaining,1048576))
                assert data
                interior.update(data)
                out.write(data)
                remaining-=len(data)
            f.seek(z*width,1)
            out.write(v)
        assert not f.read(1)
    return dict(k=k,core=interior.hexdigest(),output=filehash(dst),ops=sizes[4],qubits=sizes[1],paid=sizes[5],boundary=2*l+r,saved=304521-2*l-r)


W=[None]*161+[
    [33, 828, 834],[33, 831, 836],[33, 829, 835],[33, 829, 836],[33, 833, 834],
    [33, 833, 836],[33, 830, 835],[33, 832, 834],[33, 832, 835],[49, 828, 833, 835],
    [33, 831, 828],[33, 830, 833],[33, 829, 828],[33, 832, 833],[33, 834, 836],
    [49, 828, 833, 834],[33, 834, 836],[33, 832, 833],[33, 829, 828],[33, 830, 833],
    [33, 831, 828],[49, 829, 832, 836],[33, 829, 828],[33, 832, 833],[49, 828, 833, 834],
    [33, 832, 833],[33, 829, 828],[33, 829, 831],[33, 832, 830],[33, 835, 836],
    [49, 831, 830, 835],[33, 835, 836],[33, 832, 830],[33, 829, 831],[33, 831, 828],
    [33, 830, 833],[33, 834, 835],[33, 834, 836],[49, 828, 833, 834],[33, 834, 836],
    [33, 834, 835],[33, 830, 833],[33, 831, 828],[33, 834, 837],[33, 835, 837],
    [33, 835, 839],[49, 834, 835, 838],[33, 836, 837],[33, 836, 838],[33, 836, 839],
    [49, 834, 836, 839],[49, 835, 836, 837],[80, 834, 100788],[80, 835, 100787],[80, 836, 100786],
    [144, 828, 100788],[144, 831, 100786],[144, 829, 100787],[144, 829, 100786],[144, 833, 100788],
    [144, 833, 100786],[144, 830, 100787],[144, 832, 100788],[144, 832, 100787],[160, 828, 833, 100788],
    [160, 828, 830, 100787],[160, 828, 832, 100786],[160, 831, 833, 100787],[160, 831, 830, 100786],[160, 831, 832, 100788],
    [160, 831, 832, 100787],[160, 829, 833, 100786],[160, 829, 830, 100788],[160, 829, 830, 100787],[160, 829, 832, 100787],
    [160, 829, 832, 100786],[33, 833, 828],[33, 830, 831],[33, 832, 829],[49, 828, 837, 835],
    [33, 831, 828],[33, 838, 837],[33, 829, 828],[33, 839, 837],[33, 834, 836],
    [49, 828, 837, 834],[33, 834, 836],[33, 839, 837],[33, 829, 828],[33, 838, 837],
    [33, 831, 828],[49, 829, 839, 836],[33, 829, 828],[33, 839, 837],[49, 828, 837, 834],
    [33, 839, 837],[33, 829, 828],[33, 829, 831],[33, 839, 838],[33, 835, 836],
    [49, 831, 838, 835],[33, 835, 836],[33, 839, 838],[33, 829, 831],[33, 831, 828],
    [33, 838, 837],[33, 834, 835],[33, 834, 836],[49, 828, 837, 834],[33, 834, 836],
    [33, 834, 835],[33, 838, 837],[33, 831, 828],[80, 828, 100786],[80, 831, 100787],
    [80, 829, 100788],[49, 833, 837, 831],[33, 830, 833],[33, 838, 837],[33, 832, 833],
    [33, 839, 837],[33, 828, 829],[49, 833, 837, 828],[33, 828, 829],[33, 839, 837],
    [33, 832, 833],[33, 838, 837],[33, 830, 833],[49, 832, 839, 829],[33, 832, 833],
    [33, 839, 837],[49, 833, 837, 828],[33, 839, 837],[33, 832, 833],[33, 832, 830],
    [33, 839, 838],[33, 831, 829],[49, 830, 838, 831],[33, 831, 829],[33, 839, 838],
    [33, 832, 830],[33, 830, 833],[33, 838, 837],[33, 828, 831],[33, 828, 829],
    [49, 833, 837, 828],[33, 828, 829],[33, 828, 831],[33, 838, 837],[33, 830, 833],
    [80, 833, 100785],[80, 830, 100784],[80, 832, 100783],[33, 837, 833],[33, 838, 833],
    [33, 838, 832],[49, 837, 838, 830],[33, 839, 833],[33, 839, 830],[33, 839, 832],
    [49, 837, 839, 832],[49, 838, 839, 833],[160, 834, 833, 100786],[160, 834, 830, 100787],[160, 834, 832, 100788],
    [160, 835, 833, 100787],[160, 835, 830, 100788],[160, 835, 832, 100786],[160, 835, 832, 100787],[160, 836, 833, 100788],
    [160, 836, 830, 100786],[160, 836, 830, 100787],[160, 836, 832, 100787],[160, 836, 832, 100788],[160, 828, 833, 100785],
    [160, 828, 830, 100784],[160, 828, 832, 100783],[160, 831, 833, 100784],[160, 831, 830, 100783],[160, 831, 832, 100785],
    [160, 831, 832, 100784],[160, 829, 833, 100783],[160, 829, 830, 100785],[160, 829, 830, 100784],[160, 829, 832, 100784],
    [160, 829, 832, 100783],[80, 833, 100783],[80, 830, 100784],[80, 832, 100785],[129, 100783],
    [16, 837],[16, 838],[16, 839],[32, 838, 839],[1],
    [129, 100784],[16, 839],[32, 837, 838],[1],[129, 100785],
    [16, 838],[16, 839],[32, 837, 839],[1],[80, 837, 100785],
    [80, 838, 100784],[80, 839, 100783],[144, 834, 100785],[144, 835, 100783],[144, 836, 100784],
    [144, 836, 100783],[144, 828, 100785],[144, 828, 100783],[144, 831, 100784],[144, 829, 100785],
    [144, 829, 100784],[160, 834, 828, 100785],[160, 834, 831, 100784],[160, 834, 829, 100783],[160, 835, 828, 100784],
    [160, 835, 831, 100783],[160, 835, 829, 100785],[160, 835, 829, 100784],[160, 836, 828, 100783],[160, 836, 831, 100785],
    [160, 836, 831, 100784],[160, 836, 829, 100784],[160, 836, 829, 100783],]
F=(1<<64)-1
def add(P,x,val):
    while x:
        i=x.bit_length()
        if i not in P:P[i]=(x,val);return True
        a,b=P[i];x^=a;val^=b
    return False
def rem(P,x):
    v=0
    for i in sorted(P,reverse=True):
        if (x>>(i-1))&1:x^=P[i][0];v^=P[i][1]
    return x,v
def span(values):
    L=[0]
    for x in values:L+=[v^x for v in L]
    return L
def truth_table():
    bits=[sum((x>>i&1)<<x for x in range(64)) for i in range(6)]
    q=[0]*900
    q[828:834]=bits
    hm=[]
    for i in range(161,314):
        op,a,b,*z=W[i]
        if op==49:q[z[0]]^=q[a]&q[b]
        elif op==33:q[b]^=q[a]
        elif op==80:
            if i>=274:hm.append(q[a])
            q[a]=0
        else:assert op in (144,160)
    _log('nonzero',[(i,q[i].bit_count()) for i in range(828,840)if q[i]])
    active=[j for j in range(900)if q[j]];Q=[q[j]for j in active]
    assert len(Q)==9 and len(hm)==6
    rows=[F]+Q+[u&v for u,v in combinations(Q,2)]
    B={}
    for j,x in enumerate(rows):add(B,x,1<<j)
    _log('free phase rank',len(B))
    want=[rem(B,x)[0]for x in span(hm)]
    _log('goals',len(set(want)))
    # Project cubic terms into the quotient modulo constants, Z and CZ phases.
    C=[rem(B,a&b&c)[0] for a,b,c in combinations(Q,3)]
    _log('rank3',len(B))
    for x in C:add(B,x,0)
    _log('with cubic',len(B))
    out=dict(active=active,Q=Q,hm=hm,goal=want,cube=C)
    return out

def prove(d):
    q=[0]*900
    for j,x in zip(d['active'],d['Q']):q[j]=x
    for row in W[314:323]:
        op,a,b,t=(row+[0])[:4]
        if op==33:q[b]^=q[a]
        elif op==49:q[t]^=q[a]&q[b]
        else:raise ValueError(op)
    for h,i in enumerate([274,275,276,311,312,313]):
        k=W[i][-1];p=0
        for op,a,b,c in W[323:347]:
            assert op==160
            if c==k:p^=q[a]&q[b]
        assert d['hm'][h]==p,(h,(d['hm'][h]^p).bit_count())


def cubes(d,include2=True):
    Q=d['Q'];A=span(Q);Z=d['goal']
    rows=[F]+Q+[u&v for u,v in combinations(Q,2)]
    B={}
    for j,x in enumerate(rows):add(B,x,1<<j)
    units=[rem(B,1<<j)[0] for j in range(64)]
    # A linear projection onto the quotient by quadratic phases.
    tab=[span(units[i:i+8]) for i in range(0,64,8)]
    def keys(v):
        return (tab[0][v&255]^tab[1][(v>>8)&255]^tab[2][(v>>16)&255]^tab[3][(v>>24)&255]^
                tab[4][(v>>32)&255]^tab[5][(v>>40)&255]^tab[6][(v>>48)&255]^tab[7][v>>56])
    C={0:[]};tries=0
    for i,j,k in combinations([1<<u for u in range(9)],3):
        for a in range(i,2*i):
            for b in range(j,2*j):
                if b&i:continue
                ab=A[a]&A[b]
                for c in range(k,2*k):
                    if c&(i|j):continue
                    p=keys(ab&A[c])
                    if p not in C:C[p]=[(a,b,c)]
                    tries+=1
    _log('tested',tries,'different',len(C),'single',sum(g in C for g in Z))
    actions=[]
    for g in Z:
        if g in C:actions.append(C[g])
        elif include2:
            actions.append(next((C[h]+C[h^g]for h in C if h^g in C),None))
        else:actions.append(None)
    _log('costs',Counter(3 if r is None else len(r)for r in actions))
    if include2:
        _log('saving',sum(3-len(r)for r in actions if r is not None)/64)

    return actions

def gates(controls,Q,coeffs):
    # Gather three independent parities by reversible row additions.
    M=list(controls);rows=[]
    for j in range(3):
        # Eliminate column bits across all controls via the same CNOT sequence.
        piv=next(x for x in range(9) if x not in rows and M[j]>>x&1)
        for i in range(9):
            if i==piv or not M[j]>>i&1:continue
            coeffs.append((33,Q[i],Q[piv]))
            for h in range(3):
                if M[h]>>piv&1:M[h]^=1<<i
        rows.append(piv)
    assert M==[1<<i for i in rows]
    return rows
def choose(d,actions):
    active=d['active'];Q=d['Q'];A=span(Q)
    free=[F]+Q+[u&v for u,v in combinations(Q,2)]
    zops=[(16,active[0])]+[(16,j)for j in active]+[(32,i,j)for i,j in combinations(active,2)]
    B={}
    for j,x in enumerate(free):add(B,x,1<<j)
    records=[]
    for s,acts in enumerate(actions):
        if acts is None:records.append(None);continue
        target=span(d['hm'])[s];cost=0;ops=[]
        for a,b,c in acts:
            target^=A[a]&A[b]&A[c]
            w=[]
            i,j,k=gates([a,b,c],active,w)
            ops+=w+[(48,active[i],active[j],active[k])]+w[::-1]
            cost+=1
        res,coef=rem(B,target)
        assert res==0 and not coef&1
        for h,op in enumerate(zops):
            if (coef>>h)&1:ops.append(op)
        # Replay the actual gates on every input.
        state=dict(zip(active,Q));phase=0
        for op,a,*x in ops:
            if op==16:phase^=state[a]
            if op==33:state[x[0]]^=state[a]
            if op==32:phase^=state[a]&state[x[0]]
            if op==48:phase^=state[a]&state[x[0]]&state[x[1]]
        assert state==dict(zip(active,Q))and phase==span(d['hm'])[s]
        records.append(ops)
    return records


def makepatch(d,actions):
    free=d['active'];q=d['Q']
    slots=[828,831,829,833,830,832];bits=[100786,100787,100788,100785,100784,100783]
    def early(extra,unknown):
        live=free+slots[extra:]
        vals=q+d['hm'][extra:]
        assert len(set(live))==len(vals)
        tab={};gates=[]
        for i,v in enumerate(vals):
            add(tab,v,1<<len(gates));gates.append([16,live[i]])
        for i,j in combinations(range(len(vals)),2):
            add(tab,vals[i]&vals[j],1<<len(gates));gates.append([32,live[i],live[j]])
        out=[]
        for t in unknown:
            r,c=rem(tab,d['hm'][t]);assert not r
            out+=[[g[0]|128,*g[1:],bits[t]]for j,g in enumerate(gates)if (c>>j)&1]
        return out
    prefix=early(3,[0,1,2])+W[311:312]+early(4,[3])+W[312:314]
    plans=choose(d,actions)
    def choose_rows(u,mode):
        if not u:return []
        rows=plans[u<<4]
        if mode==-1:return [list(g)for g in rows if g[0] in (16,32)]
        return [[33,w,k]for m,k in zip(actions[u<<4][mode],[833,830,832]) for j,w in enumerate(free) if (m>>j)&1]
    def tree(i,u,mode):
        if i==6:return choose_rows(u>>4,mode)
        b=bits[i]
        return [[129,b]]+tree(i+1,u|(1<<i),mode)+[[1],[66,b],[129,b]]+tree(i+1,u,mode)+[[1],[66,b]]
    new=prefix+[[64,100785],[193,100785,100784],[193,100785,100783]]+tree(4,0,-1)
    for m in (0,1):
        t=tree(4,0,m)
        new+=t+[[176,833,830,832,100785]]+t
    _log('conditional cost',sum(o[0]==176 for o in new)*.75,'size',len(new),'orig',54)
    return new
def check_all(repl,d):
    for i in range(64):
        A={k:v for k,v in zip(d['active'],d['Q'])}
        A.update(dict(zip([833,830,832],d['hm'][3:])))
        bits={b:(i>>j)&1 for j,b in enumerate([100786,100787,100788,100785,100784,100783])}
        b0=bits.copy()
        parity=span(d['hm'][:3])[i&7]
        cost=0
        enabled=[1]
        for op,*args in repl:
            if op==129:enabled.append(enabled[-1]&bits[args[0]]);continue
            if op==1:enabled.pop();continue
            if not enabled[-1]:continue
            if op==66:bits[args[0]]^=1;continue
            if op==64:bits[args[0]]=0;continue
            if op==193:bits[args[0]]|=bits[args[1]];continue
            if op&128:
                if not bits[args.pop()]:continue
                op-=128
            a=args[0]
            if op==80:
                if bits[args[1]]:parity^=A[a]
                A[a]=0
            elif op==16:parity^=A[a]
            elif op==32:parity^=A[a]&A[args[1]]
            elif op==33:A[args[1]]^=A[a]
            elif op==48:parity^=A[a]&A[args[1]]&A[args[2]];cost+=1
            else:raise ValueError(op)
        b0[100785]=int(bool(i>>4))
        assert parity==0 and bits==b0 and enabled==[1]
        assert cost==(2 if i>>4 else 0)
        assert all(A[k]==v for k,v in zip(d['active'],d['Q']))and all(not A[k] for k in [833,830,832])
    _log('64 x 64 PASS')


def channels(op):
    a=[1]+[[],[7],[5,6],[2,3,4]][op>>4&3]
    return a+([8] if op&64 else [])+([9] if op&128 else [])
def pack_rows(rows):
    streams={i:bytearray() for i in range(1,10)}
    for row in rows:
        assert len(row)==len(channels(row[0]))
        for i,x in zip(channels(row[0]),row):
            streams[i].extend(struct.pack('<B' if i==1 else '<I',x))
    return streams
def splice(src,dst,original,new,off):
    before=pack_rows(original)
    after=pack_rows(new)
    with src.open('rb')as f,dst.open('xb')as out:
        head=bytearray(f.read(104))
        sizes=list(struct.unpack_from('<4I9Q',head,16))
        assert sizes[:6]==[2,900,106024,4165,165355970,317265]
        for i,col in enumerate([1,2,5,7,8,9],4):
            sizes[i]+=(len(after[col])-len(before[col]))//(1 if col==1 else 4)
        assert sizes[4:6]==[165356207,317264]
        struct.pack_into('<4I9Q',head,16,*sizes)
        out.write(head)
        for _ in range(4165):
            a=f.read(16)
            t,n=struct.unpack('<QQ',a)
            assert t==0 and 0<n<300
            out.write(a+f.read(n))
        def transfer(n):
            while n:
                block=f.read(min(n,1<<20))
                assert block
                out.write(block);n-=len(block)
        for i in range(1,12):
            tag,n=struct.unpack('<QQ',f.read(16))
            assert tag==i
            if i>9:
                out.write(struct.pack('<QQ',tag,n));transfer(n);continue
            u,v=before[i],after[i];skip=off[i]*(1 if i==1 else 4)
            assert skip+len(u)<=n
            out.write(struct.pack('<QQ',tag,n+len(v)-len(u)))
            transfer(skip)
            assert f.read(len(u))==u
            out.write(v)
            transfer(n-skip-len(u))
        assert not f.read(1)
    with dst.open('rb')as f:h=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(sha=h,fields=sizes,old=len(original),new=len(new))

offsets={1: 118924460, 2: 58456, 3: 58456, 4: 58456, 5: 6688629, 6: 6688629, 7: 23369, 8: 50387676, 9: 53137182}


def areeb(src, dst_path):
    """Areeb Ali's conditional phase offset on 14a1e38b. Returns (sha256, old branch costs, new branch costs)."""
    from pathlib import Path
    import shutil, struct
    import itertools as it
    def shaf(p):
        with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
    def solve_span(pairs,goal):
        basis={}
        for value,mask in pairs:
            while value:
                b=value.bit_length()
                if b not in basis:
                    basis[b]=value,mask
                    break
                a,m=basis[b]
                value^=a
                mask^=m
        sol=0
        while goal:
            if goal.bit_length() not in basis:return None
            a,m=basis[goal.bit_length()]
            goal^=a
            sol^=m
        return sol

    def bits_of(n):
        return [i for i in range(n.bit_length()) if n>>i&1]



    # Local gate data from Atakan Aldemir, One Square, Two XOR Networks V2 (Apache 2.0), rows 161 through 313.
    # Independent search over affine measurement bases and conditional phase offsets.
    rowsDQ=[[33,828,834],[33,831,836],[33,829,835],[33,829,836],[33,833,834],[33,833,836],[33,830,835],[33,832,834],[33,832,835],[49,828,833,835],[33,831,828],[33,830,833],[33,829,828],[33,832,833],[33,834,836],[49,828,833,834],[33,834,836],[33,832,833],[33,829,828],[33,830,833],[33,831,828],[49,829,832,836],[33,829,828],[33,832,833],[49,828,833,834],[33,832,833],[33,829,828],[33,829,831],[33,832,830],[33,835,836],[49,831,830,835],[33,835,836],[33,832,830],[33,829,831],[33,831,828],[33,830,833],[33,834,835],[33,834,836],[49,828,833,834],[33,834,836],[33,834,835],[33,830,833],[33,831,828],[33,834,837],[33,835,837],[33,835,839],[49,834,835,838],[33,836,837],[33,836,838],[33,836,839],[49,834,836,839],[49,835,836,837],[80,834,100788],[80,835,100787],[80,836,100786],[144,828,100788],[144,831,100786],[144,829,100787],[144,829,100786],[144,833,100788],[144,833,100786],[144,830,100787],[144,832,100788],[144,832,100787],[160,828,833,100788],[160,828,830,100787],[160,828,832,100786],[160,831,833,100787],[160,831,830,100786],[160,831,832,100788],[160,831,832,100787],[160,829,833,100786],[160,829,830,100788],[160,829,830,100787],[160,829,832,100787],[160,829,832,100786],[33,833,828],[33,830,831],[33,832,829],[49,828,837,835],[33,831,828],[33,838,837],[33,829,828],[33,839,837],[33,834,836],[49,828,837,834],[33,834,836],[33,839,837],[33,829,828],[33,838,837],[33,831,828],[49,829,839,836],[33,829,828],[33,839,837],[49,828,837,834],[33,839,837],[33,829,828],[33,829,831],[33,839,838],[33,835,836],[49,831,838,835],[33,835,836],[33,839,838],[33,829,831],[33,831,828],[33,838,837],[33,834,835],[33,834,836],[49,828,837,834],[33,834,836],[33,834,835],[33,838,837],[33,831,828],[80,828,100786],[80,831,100787],[80,829,100788],[49,833,837,831],[33,830,833],[33,838,837],[33,832,833],[33,839,837],[33,828,829],[49,833,837,828],[33,828,829],[33,839,837],[33,832,833],[33,838,837],[33,830,833],[49,832,839,829],[33,832,833],[33,839,837],[49,833,837,828],[33,839,837],[33,832,833],[33,832,830],[33,839,838],[33,831,829],[49,830,838,831],[33,831,829],[33,839,838],[33,832,830],[33,830,833],[33,838,837],[33,828,831],[33,828,829],[49,833,837,828],[33,828,829],[33,828,831],[33,838,837],[33,830,833],[80,833,100785],[80,830,100784],[80,832,100783]]
    import itertools as it
    def spanDQ(v):
        b=[0]
        for x in v:b+=[y^x for y in b]
        return b
    def redDQ(q):
        d={}
        for v in q+[a&b for a,b in it.combinations(q,2)]:
            for k in sorted(d,reverse=True):
                if v>>k&1:v^=d[k]
            if v:d[v.bit_length()-1]=v
        def calc(v):
            for k in sorted(d,reverse=True):
                if v>>k&1:v^=d[k]
            return v
        lut=[spanDQ([calc(1<<(i+j)) for j in range(8)]) for i in range(0,64,8)]
        def fast(v):
            return lut[0][v&255]^lut[1][v>>8&255]^lut[2][v>>16&255]^lut[3][v>>24&255]^lut[4][v>>32&255]^lut[5][v>>40&255]^lut[6][v>>48&255]^lut[7][v>>56]
        return fast
    def truthDQ():
        q=[0]*900
        for i in range(6):q[828+i]=sum((j>>i&1)<<j for j in range(64))
        h=[]
        for idx,(op,a,b,*rest) in enumerate(rowsDQ,161):
            if op==33:q[b]^=q[a]
            elif op==49:q[rest[0]]^=q[a]&q[b]
            elif op==80:
                if idx>=274:h.append(q[a])
                q[a]=0
            else:assert op in [144,160]
        return [v for v in q if v],h
    Qd,Hd=truthDQ()
    red=redDQ(Qd)
    assert len(Qd)==9 and len(Hd)==6
    S=spanDQ(Qd)
    def enum_cubics():
        c={}
        for i,j,k in it.combinations(range(9),3):
            a,b,f=1<<i,1<<j,1<<k
            J=[y for y in range(b,b*2) if not y&a]
            K=[z for z in range(f,f*2) if not z&(a|b)]
            for x in range(a,a*2):
                for y in J:
                    xy=S[x]&S[y]
                    for z in K:c.setdefault(red(xy&S[z]),(x,y,z))
        return c
    cubesD=enum_cubics()
    def testbasis(H):
        targets=spanDQ(H)
        good=[]
        for i,h in enumerate(targets[1:],1):
            shift=red(h)
            options=set(spanDQ([shift]+[red(h&q) for q in Qd]))
            for j,f in enumerate(targets[1:],1):
                if j>=(i^j):continue
                g=red(f)
                if g in options:good.append((i,j,0));continue
                for x in options:
                    if g^x in cubesD and g^x^shift in cubesD:
                        good.append((i,j,x));break
        _log('viable bases',len(good),good[:4])
        return good
    _log('distinct cubic effects',len(cubesD))
    sol3=testbasis(Hd[3:])
    sol6=testbasis(Hd)

    import struct
    dqfile=Path(src)
    # Atakan V2 offsets and KMB column layout
    offsetD=[0,118924460,58456,58456,58456,6688629,6688629,23369,50387676,53137182]
    def channelsD(op):
        return [1]+[[],[7],[5,6],[2,3,4]][op>>4&3]+([8] if op&64 else [])+([9] if op&128 else [])
    def readD(f):
        head=f.read(104)
        sizes=list(struct.unpack_from('<4I9Q',head,16))
        assert sizes[:6]==[2,900,106024,4165,165356207,317264]
        for _ in range(4165):
            t,n=struct.unpack('<QQ',f.read(16))
            f.seek(n,1)
        cols={}
        for i in range(1,12):
            tag,n=struct.unpack('<QQ',f.read(16))
            assert tag==i
            cols[i]=(f.tell(),n)
            f.seek(n,1)
        return head,sizes,cols
    def readRowsD():
        with dqfile.open('rb') as f:
            head,sizes,cols=readD(f)
            p={}
            for j in range(1,10):
                f.seek(cols[j][0]+offsetD[j]*(1 if j==1 else 4))
                p[j]=iter(f.read(600) if j==1 else struct.unpack('<600I',f.read(2400)))
            rows=[]
            for _ in range(150+291+24):
                op=next(p[1]);rows.append([op]+[next(p[j]) for j in channelsD(op)[1:]])
            return rows
    rd=readRowsD()
    assert rd[:150]==rowsDQ[:150]
    _log('hmr',[(i,r) for i,r in enumerate(rd) if r[0]==80][-6:])
    _log('basis',[(i,j,x) for i,j,x in sol3 if i==4 and j==2])
    _log('last',rd[441:444])

    # Conditional phase offset while the last nonlinear wire is still live
    Dlive=[828,829,831,834,835,836,837,838,839]
    def expressDQ(vals,wires,target):
        pairs=[(x,[16,j]) for x,j in zip(vals,wires)]+[(vals[a]&vals[b],[32,wires[a],wires[b]]) for a,b in it.combinations(range(len(vals)),2)]
        m=solve_span([(v,1<<j) for j,(v,g) in enumerate(pairs)],target)
        assert m is not None
        return [pairs[j][1] for j in bits_of(m)]
    def synthD():
        b4,b5,b0=100784,100783,100785
        h,f=Hd[5],Hd[4]
        x=next(x for i,j,x in sol3 if (i,j)==(4,2))
        mask=solve_span([(red(v),1<<j) for j,v in enumerate([h]+[h&q for q in Qd])],x)
        off=spanDQ([h]+[h&q for q in Qd])[mask]
        gatesOff=expressDQ(Qd+[h],Dlive+[832],off)
        extra=[[g[0]+128,*g[1:],b4] for g in gatesOff]
        assert rd[213:215]==[[80,830,b4],[80,832,b5]] and rd[:150]==rowsDQ[:150]
        # For b4=0,b5=1, the two one-cubic solutions cancel their common offset.
        AB=[cubesD[red(f^off)],cubesD[red(f^off^h)]]
        plan={0:[],1:[AB[0]],2:AB,3:[AB[1]]}
        def synth(u,mode):
            terms=plan[u]
            if mode==0:
                v=off^f if u&1 else 0
                if u&2:v^=h
                for a,b,c in terms:v^=S[a]&S[b]&S[c]
                return expressDQ(Qd,Dlive,v)
            if mode>len(terms):return []
            return [[33,Dlive[j],w] for t,w in zip(terms[mode-1],(833,830,832)) for j in bits_of(t)]
        def cond(b,yes,no):
            if not yes and not no:return []
            return ([[129,b]]+yes+[[1]] if yes else [])+([[66,b],[129,b]]+no+[[1],[66,b]] if no else [])
        def branch(mode):
            r=[synth(u,mode) for u in range(4)]
            return cond(b4,cond(b5,r[3],r[1]),cond(b5,r[2],r[0]))
        pre=rd[150:214]+extra+[rd[214]]+[[64,b0],[193,b0,b4],[193,b0,b5]]+branch(0)
        t=branch(1);z=synth(2,2)
        return pre+t+[[176,833,830,832,b0]]+t+cond(b4,[],z+[[176,833,830,832,b5]]+z)
    patchD=synthD()
    def replayD(patch):
        costs=[]
        for u in range(64):
            wires=dict(zip(Dlive+[833,830,832],Qd+Hd[3:]))
            flags={100786:(u&1),100787:u>>1&1,100788:u>>2&1,100785:u>>3&1,100784:u>>4&1,100783:u>>5&1}
            final=flags.copy();final[100785]=int(u>=16)
            sign=spanDQ(Hd[:3])[u&7];cost=0;stack=[1]
            for op,*a in patch:
                if op==129:stack.append(stack[-1]&flags[a[0]]);continue
                if op==1:stack.pop();continue
                if not stack[-1]:continue
                if op>=128:
                    if not flags[a.pop()]:continue
                    op-=128
                i=a[0]
                if op==64:flags[i]=0
                elif op==65:flags[i]=1
                elif op==66:flags[i]^=1
                elif op==80:
                    if flags[a[1]]:sign^=wires[i]
                    wires[i]=0
                elif op==16:sign^=wires[i]
                elif op==32:sign^=wires[i]&wires[a[1]]
                elif op==33:wires[a[1]]^=wires[i]
                elif op==48:sign^=wires[i]&wires[a[1]]&wires[a[2]];cost+=1
                else:raise ValueError(op)
            assert not sign and flags==final and stack==[1] and wires==dict(zip(Dlive+[833,830,832],Qd+[0,0,0])),(u,sign)
            costs.append(cost)
        return costs
    oldD=replayD(rd[150:441]);newD=replayD(patchD)
    _log('4096 phase, wire, bit and reset cases each',len(patchD),oldD[::16],newD[::16],np.mean(oldD),np.mean(newD))

    # Stream KMB columns, compare the replaced bytes, and keep the rest intact.
    def encodeD(rows):
        a=[bytearray() for _ in range(10)]
        for row in rows:
            cols=channelsD(row[0])
            assert len(cols)==len(row)
            for j,v in zip(cols,row):a[j].extend(struct.pack('<B' if j==1 else '<I',v))
        return a
    def writeD():
        src=encodeD(rd)
        dst=encodeD(rd[:150]+patchD+rd[441:])
        path=Path(dst_path)
        with dqfile.open('rb') as f,path.open('wb') as g:
            header,sz,cols=readD(f)
            for i,c in enumerate([1,2,5,7,8,9],4):
                sz[i]+=(len(dst[c])-len(src[c]))//(1 if c==1 else 4)
            assert sz[4:6]==[165356152,317264]
            g.write(header[:16]+struct.pack('<4I9Q',*sz))
            f.seek(104)
            def copy_n(n):
                while n>0:
                    b=f.read(min(n,1<<22));assert b
                    g.write(b);n-=len(b)
            copy_n(cols[1][0]-16-104)
            for j in range(1,10):
                pos,n=cols[j]
                assert f.tell()==pos-16
                f.seek(pos)
                g.write(struct.pack('<QQ',j,n+len(dst[j])-len(src[j])))
                before=offsetD[j]*(1 if j==1 else 4)
                copy_n(before)
                assert f.read(len(src[j]))==src[j]
                g.write(dst[j]);copy_n(n-before-len(src[j]))
            shutil.copyfileobj(f,g,1<<22)
        return path
    trialD=writeD()
    assert oldD==[0]*16+[2]*48 and newD==[0]*16+[1]*16+[2]*16+[1]*16
    assert len(patchD)==236 and len(rd[150:441])==291
    return shaf(trialD), oldD, newD


def _sha(p):
    with open(p, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def build(src, out, work, areeb_step=True, square_out=None):
    """f05f4d57 -> one-square boundary -> phase rewrite (14a1e38b) [-> Areeb's offset (8c412818)]."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    k = 1
    plan_s = basis_plan(transpose(powers[k]), 36)
    plan_m = basis_plan(powers[12 - k], 36)
    step1 = work / 'square_boundary.kmb'
    step2 = work / 'square_signed.kmb'
    for p in (step1, step2, Path(out)):
        if p.exists():
            p.unlink()
    r1 = make_boundary(Path(src), step1, k, plan_s, plan_m)
    d = truth_table()
    prove(d)
    actions = cubes(d)
    assert len(actions) == 64 and not actions[0] and all(len(x) == 2 for x in actions[1:])
    patch = makepatch(d, actions)
    check_all(patch, d)
    assert len(patch) == 291 and sum(r[0] == 176 for r in patch) == 2
    offsets = {1: 118924460, 2: 58456, 3: 58456, 4: 58456, 5: 6688629, 6: 6688629, 7: 23369, 8: 50387676, 9: 53137182}
    final = step2 if areeb_step else Path(out)
    r2 = splice(step1, final, W[161:389], W[161:311] + patch + W[365:389], offsets)
    step1.unlink()
    res = dict(boundary_sha=r1['output'], boundary_match=r1['output'] == BOUNDARY_SHA, square_sha=r2['sha'],
               square_match=r2['sha'] == SQUARE_SHA, static_toffolis=r2['fields'][5], ops=r2['fields'][4])
    if areeb_step:
        h, old, new = areeb(step2, out)
        if square_out:
            Path(square_out).unlink(missing_ok=True)
            step2.rename(square_out)
            res['square_out'] = str(square_out)
        else:
            step2.unlink()
        res.update(areeb_sha=h, areeb_match=h == AREEB_SHA, branch_costs_before=old[::16], branch_costs_after=new[::16])
    res['sha256'] = _sha(out)
    res['expected'] = AREEB_SHA if areeb_step else SQUARE_SHA
    res['match'] = res['sha256'] == res['expected']
    return res


def cmd_dqi_square(a):
    src, out = Path(a['src']), Path(a['out'])
    sha_in = _sha(src)
    if sha_in != V5_SHA:
        raise ValueError(f'dqi_square needs Atakan Aldemir V5 {V5_SHA[:8]}, got {sha_in[:8]}')
    res = build(src, out, a.get('work', str(out.parent / 'dqi_square_work')), bool(a.get('areeb', True)),
                a.get('square_out'))
    res['out'] = str(out)
    return res
