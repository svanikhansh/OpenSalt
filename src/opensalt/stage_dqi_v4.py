"""Atakan Aldemir's "QCC: Measure Early, Fix the Phase Later" V4 dqi passes (Dec 31 2026, Apache-2.0), on his
Measure Early V3 decoder (6bf5eecb, which stage_dqi_cache rebuilds from the one-square decoder):

* 4B, remove commuting gate pairs: a CX / CZ / X / Z that meets its twin with nothing in between that changes its
  controls or reads its target cancels (logical wires followed through unconditional SWAPs, branch boundaries and
  chunk boundaries close the search), and a conditional block holding one SWAP or bit store folds into one
  conditional instruction (163,116,849 ops, 4d7d5657);
* 4C, carry an equality result across adjacent sibling branches: s <- s ^ z ^ x replaces a reset and two
  controlled inversions (643,629 resets, 162,473,220 ops, 0ace79af).

No measurement, output wire or paid operation changes: the same 317,248 static paid gates and 900 qubits, so the
same cost at a draw as 6bf5eecb. The bytes, and so the leaderboard draw, are new: 0ace79af drew clean on the public
board (LB 34.03365 for his V4 and youdai0429's fork of it). Code cells 31, 34 and 35 unchanged; build() chains
them with his digest checks. Needs numba (in the Kaggle image).
"""
import hashlib
from pathlib import Path

SOURCE_SHA = '6bf5eecb491d29e0a861a9cf8788a453a083e89dee8dcc5522af141db72d2ea5'
COMMUTED_SHA = '4d7d5657f35f67c1ce89cd765e6b7c7b41f2f14c9bf1a77799a17bba4ad3e9f5'
V4_SHA = '0ace79afe56467951eb891743bb7fe2946393da5f4d7aefb32f8e48a600d83fe'


# ---- Atakan Aldemir V4, code cell 31 (unchanged) ----
import struct
import numpy as np

def layout65(p):
    with p.open('rb') as stream:
        h = stream.read(104)
        fields = list(struct.unpack_from('<4I9Q', h, 16))
        assert fields[:4] == [2, 900, 106024, 4165]
        for j in range(fields[3]):
            k, n = struct.unpack('<QQ', stream.read(16))
            assert k == 0
            stream.seek(n, 1)
        pos = [(0, stream.tell())]
        for j in range(1, 12):
            k, n = struct.unpack('<QQ', stream.read(16))
            assert k == j
            pos.append((stream.tell(), n))
            stream.seek(n, 1)
        assert not stream.read(1)
        return (fields, pos)

def streams(path, step=196608):
    h, S = layout65(path)
    pos = [p[0] for p in S]
    table = np.zeros((256, 10), 'u4')
    for c in range(256):
        ids = [1] + [[], [7], [5, 6], [2, 3, 4]][c >> 4 & 3] + ([8] if c & 64 else []) + ([9] if c & 128 else [])
        table[c, ids] = 1
    with path.open('rb') as src:
        for start in range(0, h[4], step):
            src.seek(pos[1])
            A = np.frombuffer(src.read(min(step, h[4] - start)), dtype='u1')
            pos[1] += len(A)
            n = np.bincount(A, minlength=256) @ table
            z = [None, A]
            for j in range(2, 10):
                src.seek(pos[j])
                z.append(np.frombuffer(src.read(int(n[j]) * 4), dtype='<u4'))
                pos[j] += int(n[j]) * 4
            yield (start, A, z)
    assert all((pos[i] == sum(S[i]) for i in range(1, 10)))

from numba import njit

@njit
def commuting_pairs(op, left, right, single, a3, b3, c3):
    # A controlled XOR commutes past a read of its control or an XOR to its target.
    # Reassign logical labels on an unconditional SWAP. Close the search at a branch.
    n = len(op)
    live = np.arange(900, dtype=np.int32)
    changed = np.full(900, -1, np.int32)
    used = changed.copy()
    last_x = changed.copy()
    last_z = changed.copy()
    last_cx = np.full((900, 900), -1, np.int32)
    last_cz = last_cx.copy()
    drop = np.zeros(n, np.uint8)
    n1 = n2 = n3 = 0
    barrier = -1
    for i in range(n):
        t = op[i]
        arity = (t >> 4) & 3
        if arity == 0:
            if t == 129 or t == 1:
                barrier = i
            continue
        if arity == 1:
            x = live[single[n1]]
            n1 += 1
            if t == 16 or t == 144:
                if t == 16:
                    j = last_z[x]
                    if j > max(barrier, changed[x]):
                        drop[j] = drop[i] = 1
                        last_z[x] = -1
                    else:
                        last_z[x] = i
                used[x] = i
            elif t == 17 or t == 145:
                if t == 17:
                    j = last_x[x]
                    if j > max(barrier, used[x]):
                        drop[j] = drop[i] = 1
                        last_x[x] = -1
                    else:
                        last_x[x] = i
                changed[x] = i
            else:
                used[x] = changed[x] = i
            continue
        if arity == 2:
            l, r = left[n2], right[n2]
            n2 += 1
            x, y = live[l], live[r]
            if t == 33 or t == 161:
                if t == 33:
                    j = last_cx[x,y]
                    if j > max(barrier, changed[x], used[y]):
                        drop[j] = drop[i] = 1
                        last_cx[x,y] = -1
                    else:
                        last_cx[x,y] = i
                used[x] = changed[y] = i
            elif t == 32 or t == 160:
                if t == 32:
                    a, b = min(x,y), max(x,y)
                    j = last_cz[a,b]
                    if j > max(barrier, changed[a], changed[b]):
                        drop[j] = drop[i] = 1
                        last_cz[a,b] = -1
                    else:
                        last_cz[a,b] = i
                used[x] = used[y] = i
            elif t == 34:
                live[l] = y
                live[r] = x
            else:
                used[x] = used[y] = changed[x] = changed[y] = i
            continue
        x,y,z = live[a3[n3]],live[b3[n3]],live[c3[n3]]
        n3 += 1
        used[x] = used[y] = i
        if t == 49:
            changed[z] = i
        else:
            assert t == 48 or t == 176
            used[z] = i
    assert n1 == len(single) and n2 == len(left) and n3 == len(a3)
    return drop

def compile_rows(path, new_path):
    fields, offsets = layout65(path)
    allowed = {0,1,16,17,32,33,34,48,49,64,65,66,80,129,144,145,160,161,176,193,194}
    counts = np.zeros(256, dtype='i8')
    collapsed = counts.copy()
    changes = {j:[] for j in [1,5,6,7]}
    base = [0]*10
    guarded = []
    for start, op, cols in streams(path,1<<19):
        assert set(np.flatnonzero(np.bincount(op))) <= allowed
        drop = commuting_pairs(op, cols[5], cols[6], cols[7], cols[2], cols[3], cols[4]).astype(bool)
        counts += np.bincount(op[drop], minlength=256)
        middle = op[1:-1]
        sel = (op[:-2]==129) & (op[2:]==1) & ((middle==64)|(middle==65)|(middle==34))
        idx = np.flatnonzero(sel)+1
        if len(idx):
            assert not np.any(drop[idx])
            guarded.append(start+idx)
            drop[idx-1] = True
            drop[idx+1] = True
            collapsed += np.bincount(op[idx], minlength=256)
        changes[1].append(start+np.flatnonzero(drop))
        size = (op>>4) & 3
        for field,arity in [(5,2),(7,1)]:
            changes[field].append(base[field]+np.flatnonzero(drop[size==arity]))
            base[field] += len(cols[field])
    changes[6] = changes[5]
    guarded = np.concatenate(guarded)
    edits = {j:np.concatenate(values) for j,values in changes.items()}
    assert not any(counts[j] for j in set(range(256))-{16,17,32,33})
    assert all(x%2==0 for x in counts)
    assert len(edits[1])==counts.sum()+2*collapsed.sum()
    assert len(edits[5])==counts[32]+counts[33] and len(edits[7])==counts[16]+counts[17]
    original = fields.copy()
    for j,h in [(1,4),(5,6),(7,7)]:
        fields[h] -= len(edits[j])
    with path.open('rb') as src, new_path.open('xb') as out:
        header = bytearray(src.read(offsets[0][1]))
        struct.pack_into('<4I9Q',header,16,*fields)
        out.write(header)
        for j in range(1,12):
            tag, nbytes = struct.unpack('<QQ',src.read(16))
            assert tag == j and src.tell()==offsets[j][0] and nbytes==offsets[j][1]
            unit = 1 if j==1 else 4
            delete = edits.get(j, ())
            out.write(struct.pack('<QQ',tag,nbytes-len(delete)*unit))
            for p in range(0,nbytes,1<<20):
                chunk = src.read(min(1<<20,nbytes-p))
                if j not in edits:
                    out.write(chunk)
                    continue
                first,stop = p//unit,(p+len(chunk))//unit
                data = np.frombuffer(chunk,dtype='u1' if j==1 else '<u4')
                if j==1:
                    a,b=guarded.searchsorted([first,stop])
                    data=data.copy()
                    data[guarded[a:b]-first] |= 128
                a,b=delete.searchsorted([first,stop])
                if a<b:
                    keep=np.ones(len(data),bool)
                    keep[delete[a:b]-first]=False
                    data=data[keep]
                out.write(data.tobytes())
        assert not src.read(1)
    assert layout65(new_path)[0]==fields
    return dict(old_ops=original[4],new_ops=fields[4],removed=original[4]-fields[4],
                gates_removed={str(j):int(counts[j])for j in np.flatnonzero(counts)},
                guards_folded={str(j):int(collapsed[j])for j in np.flatnonzero(collapsed)},
                num_qubits=fields[1],paid_static=fields[5])


# ---- Atakan Aldemir V4, code cell 34 (unchanged) ----
@njit
def compare_deltas(ops, target, flags):
    # Keep the previous comparator result across two adjacent sibling frames.
    # In the first frame s = 1 ^ x ^ y. The second asks for 1 ^ z ^ y.
    # Updating s with x and z replaces a reset and two controlled inversions.
    last = np.full(106024, -1, np.int32)
    stack = np.empty((1024,4), np.int32)
    n = len(ops)
    edits = np.empty((n//4 + 1, 4), np.int32)
    m = b = c = depth = 0
    prior = old_s = old_x = old_y = -1
    for i in range(n):
        gate = ops[i]
        if gate == 129:
            assert depth < len(stack)
            stack[depth,0] = -1
            if i >= 3 and ops[i-3]==65 and ops[i-2]==194 and ops[i-1]==194:
                s, z, y = flags[c], flags[c-2], flags[c-1]
                if s!=z and s!=y and target[b-3]==s and target[b-2]==s and target[b-1]==s:
                    if i>=4 and ops[i-4]==1 and prior!=-1:
                        if s==old_s and y==old_y and last[old_x]<prior and last[y]<prior:
                            edits[m,0],edits[m,1] = i-3,b-3
                            edits[m,2],edits[m,3] = c-1,old_x
                            m += 1
                    stack[depth,0],stack[depth,1] = i,s
                    stack[depth,2],stack[depth,3] = z,y
            depth += 1
        elif gate == 1:
            prior = -1
            if depth:
                depth -= 1
                at = stack[depth,0]
                if at >= 0:
                    old_s,old_x,old_y = stack[depth,1],stack[depth,2],stack[depth,3]
                    if last[old_s] == at-1:
                        prior = at
        if gate & 64:
            last[target[b]] = i
            b += 1
        if gate & 128:
            c += 1
    assert b == len(target) and c == len(flags)
    return edits[:m].copy()


def rolling_equalities(path, destination):
    fields, offsets = layout65(path)
    bc = cc = 0
    fragments = []
    for start, op, col in streams(path, 1<<19):
        loc = compare_deltas(op, col[8], col[9])
        if len(loc):
            loc[:,0] += start
            loc[:,1] += bc
            loc[:,2] += cc
            fragments.append(loc)
        bc += len(col[8])
        cc += len(col[9])
    changes = np.concatenate(fragments)
    n = len(changes)
    assert all(np.all(np.diff(changes[:,k])>0) for k in range(3))
    assert fields[8:10] == [bc,cc]
    fields[4] -= n
    fields[8] -= n
    with path.open('rb') as source, destination.open('xb') as writer:
        head = bytearray(source.read(offsets[0][1]))
        struct.pack_into('<4I9Q', head, 16, *fields)
        writer.write(head)
        for j in range(1,12):
            key, size = struct.unpack('<QQ',source.read(16))
            assert key==j and (source.tell(),size)==offsets[j]
            unit = 1 if j==1 else 4
            writer.write(struct.pack('<QQ',j,size - (n*unit if j in (1,8) else 0)))
            if j in (1,8,9):
                edit = changes[:,{1:0,8:1,9:2}[j]].copy()
            for p in range(0,size,1<<20):
                chunk = source.read(min(1<<20,size-p))
                assert len(chunk)==min(1<<20,size-p)
                if j in (1,8,9):
                    a = p//unit
                    l,r = edit.searchsorted([a,a+len(chunk)//unit])
                    if r>l:
                        selected = edit[l:r] - a
                        data = np.frombuffer(chunk, dtype='u1' if j==1 else '<u4')
                        if j==9:
                            data=data.copy()
                            data[selected] = changes[l:r,3]
                        else:
                            if j==1:assert (data[selected]==65).all()
                            keep = np.ones(len(data), bool)
                            keep[selected] = False
                            data = data[keep]
                        chunk = data.tobytes()
                writer.write(chunk)
        assert not source.read(1)
    assert layout65(destination)[0]==fields
    return dict(removed=n, old_ops=fields[4]+n, new_ops=fields[4],
                num_qubits=fields[1], paid_static=fields[5])


# ---- Atakan Aldemir V4, code cell 35 (the comparator test, unchanged) ----
def test_comparator():
    def frame(parent, a,b,t,extra):
        return [(65,t),(194,t,a),(194,t,b),(129,t),*extra,(1,)]
    def replay(lines, val):
        B=[(val>>j)&1 for j in range(9)]
        C=[True]
        for t,*args in lines:
            if t==1:C.pop();continue
            if t==129:C.append(C[-1] and B[args[0]]);continue
            if not C[-1]:continue
            if t==65:B[args[0]]=1
            elif t==64:B[args[0]]=0
            elif t==194:B[args[0]]^=B[args[1]]
            else:assert t==66;B[args[0]]^=1
        assert len(C)==1
        return B
    def rewrite(lines,count):
        op=np.asarray([t[0]for t in lines],dtype='u1')
        b=np.asarray([t[1]for t in lines if t[0]&64],dtype='<u4')
        c=np.asarray([t[-1]for t in lines if t[0]&128],dtype='<u4')
        q=compare_deltas(op,b,c)
        assert len(q)==count
        drop=set(q[:,0]);c[q[:,2]]=q[:,3]
        n=iter(c.tolist())
        after=[(t[0],*t[1:-1],next(n)) if t[0]&128 else t for i,t in enumerate(lines)if i not in drop]
        assert all(replay(lines,i)==replay(after,i)for i in range(512))
    for extra,count in [(0,1),(1,1),(2,0),(3,0),(4,0),(5,1),(6,1)]:
        p=frame(0,2,3,4,[(66,extra)])
        q=frame(0,1,3,4,[(66,0)])
        rewrite([(129,7)]+p+q+[(1,)],count)
    a=frame(0,0,3,4,[(66,8)])
    b=frame(0,1,3,4,[(66,8)])
    c=frame(0,2,3,4,[(66,8)])
    rewrite(a+b+c,2)
    rewrite(a+[(66,1)]+b,0)
    rewrite(a+frame(0,2,1,4,[(66,7)]),0)
    rewrite(frame(0,5,6,7,a+b+c)+frame(0,1,6,7,b+a+c),5)

# ---- end of Atakan Aldemir's code ----


def _sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


def build(src, out):
    """6bf5eecb -> 4B -> 4C -> 0ace79af, each step checked against Atakan Aldemir's published counts and digests."""
    src, out = Path(src), Path(out)
    if _sha(src) != SOURCE_SHA:
        raise ValueError(f'dqi_v4 needs the Measure Early V3 decoder {SOURCE_SHA[:8]}')
    mid_path = out.with_name(out.stem + '_commuted.kmb')
    for p in (mid_path, out):
        if p.exists():
            p.unlink()
    compression = compile_rows(src, mid_path)
    assert compression == {'old_ops': 165350091, 'new_ops': 163116849, 'removed': 2233242,
                           'gates_removed': {'17': 26876, '32': 4856, '33': 2048156},
                           'guards_folded': {'34': 8190, '64': 49140, '65': 19347},
                           'num_qubits': 900, 'paid_static': 317248}, compression
    s_mid = _sha(mid_path)
    test_comparator()
    rolling = rolling_equalities(mid_path, out)
    mid_path.unlink()
    assert rolling == {'removed': 643629, 'old_ops': 163116849, 'new_ops': 162473220, 'num_qubits': 900,
                       'paid_static': 317248}, rolling
    return dict(sha256=_sha(out), commuted_sha256=s_mid, compression=compression, rolling=rolling)


def cmd_dqi_v4(a):
    r = build(a['src'], a['out'])
    return dict(out=a['out'], expected=V4_SHA, match=r['sha256'] == V4_SHA,
                commuted_match=r['commuted_sha256'] == COMMUTED_SHA, **r)
