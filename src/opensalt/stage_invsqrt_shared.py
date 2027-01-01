# Licensed under the Apache License, Version 2.0.
# Original circuit builder: Syed Asad Ali. Middle section: Borrun's E1073 inverse (124b6f0b, from "VQCC C10 | 33.97035
# | 20 Fewer Toffoli Gates", run 388795493; carried here as Atakan Aldemir carries it, an xz-compressed KMB blob).
# Entry/return networks: Atakan Aldemir, "QCC: Phase Checks and Shorter XOR Networks" V12 (public Kaggle notebook,
# Dec 27 2026, Apache-2.0): the text rewrite of its code cell 28 (make, mix, start19, tail19, ladder, prepare, early,
# compress and helpers), ported unchanged in behaviour. Carry reuse in its head and tail: kozykappa V36 + Atakan V6.
# Sign move (``patch``): Atakan Aldemir, "QCC: One Square, Two XOR Networks" V3 (Dec 27 2026), code cell 22: its
# 33-term sign certificate and edits, unchanged: 0ee2e5dc -> 530d96b0, -1/16 expected Toffoli per shot.
"""Atakan Aldemir's V12 inverse square root: 6e067667 + E1073 (124b6f0b) -> 0ee2e5dc.

Keeps E1073's middle section (its carry and sign handling) and rebuilds the entry and return networks so that the
three-, four- and five-way rotations share products; the measurement order then clears the threshold flags for 5.625
expected Toffolis instead of 5.78125. Expected cost per shot 1,387.15625 (E1073) -> 1,387.000 Toffolis, 36 qubits,
33 rotations, 5.5 T. HMR + conditioned Z/CZ only. E1073 is a prebuilt binary (its builder is not public), so the
notebook runs this stage only with ALLOW_PREBUILT_BINARIES.
"""
import base64
import hashlib
import lzma
from io import BytesIO
from itertools import combinations
from pathlib import Path

SOURCE_SHA = '6e0676676da03e4dd5aa00085e496712939177bc9697b1f2d52e1d374e8bb47b'
E1073_SHA = '124b6f0b959b664909bcd679b8087b93be44e4114b58b8f9a2ddd99411aca9a3'
V12_SHA = '0ee2e5dce982da9b91554af70d995ff2e2fddfc8cdf52f3369bbee94daaefd61'
PATCHED_SHA = '530d96b0a8bfa087845f45ce9cd39a42fd1e5fbd215db3cdb3e08ecf0362e662'
# Atakan Aldemir's certificate: the sign after switching to the second high-bit update when b340 and b399 are both
# one, as Z / CZ terms at KMX cuts (offsets include the 23 register declarations); [-1] is a global sign (NEG).
CERTIFICATE = [[-1], [18296, 17, 18], [18296, 17, 19], [18296, 17, 20], [18296, 18], [18296, 18, 20], [18296, 18, 21],
               [18296, 19, 20], [18296, 19, 21], [18296, 20], [18296, 20, 34], [18296, 21], [18296, 21, 34], [18296, 34],
               [18301, 32, 17], [18301, 32, 21], [18301, 32, 34], [18314, 33, 18], [18314, 33, 19], [18314, 33, 20],
               [18314, 33, 34], [18329, 35, 17], [18329, 35, 21], [18329, 35, 34], [18728, 32, 17], [18728, 32, 18],
               [18728, 32, 19], [18728, 32, 21], [18778, 33, 17], [18778, 33, 19], [18806, 33, 32], [18806, 33, 34],
               [19895, 34, 20]]


def sign_move(rows):
    """Atakan Aldemir's V3 sign move on the V12 text (code cell 22): route through the second high-bit update when
    b340 and b399 are both one (b1500 remembers the choice), with the certified sign. 1/4 of shots save 1/4."""
    assert len(rows) == 32898 and not any("b1500" in s for s in rows)
    assert rows[18295] == "HMR q33 b340" and rows[19326] == "PUSH_CONDITION if b399"
    edits = {18296: ["PUSH_CONDITION if b340", "BIT_INVERT b1500 if b399", "POP_CONDITION"]}
    for cut, *qs in CERTIFICATE:
        op = ["NEG", "Z", "CZ"][len(qs)] + "".join(" q%d" % q for q in qs)
        edits.setdefault(max(cut, 18296), []).append(op + " if b1500")
    edits[19326] = ["BIT_INVERT b399 if b1500"]
    edits[19927] = ["CZ q21 q32 if b1500"]
    edits[20377] = ["BIT_INVERT b399 if b1500"]
    revised = [s for i, line in enumerate(rows) for s in [*edits.get(i, []), line]]
    assert len(revised) == 32937
    return revised
# ---- Atakan Aldemir, "QCC: One Square, Two XOR Networks" V4 and V5 (public Kaggle notebook, Dec 28 2026,
# Apache-2.0), code cells 22 and 24, carried unchanged. V4 (080e695f): a second pair of parities for the two CCX
# gates that feed q33, (a+b)(a+c+d) + (a+b+c)(a+b+d) + b = ab + cd, so the V3 route also covers the branch b399 = 1,
# b340 = b315 = 0, b324 = b638 (b1501): a further 1/64 expected Toffoli. V5 (87e4377f): keep q25 until q35 is cleared
# and write the fourth carry straight into q28 when m546 = m610, which drops a later conditional CCZ: -13/64.
V4_SHA = '080e695ff0c8763f1b0dc8f5dc2b4bc8397a4d2f5c67d3480ebc37f38efec859'
V5_SHA = '87e4377fa186616767bd83713a7bd747f8566c399d258aa5e5944ef3f568e11a'
V4_EDITS = {18296: ['PUSH_CONDITION if b340', 'BIT_INVERT b1500 if b399', 'POP_CONDITION', 'NEG if b1500', 'CZ q17 q18 if b1500', 'CZ q17 q19 if b1500', 'CZ q17 q20 if b1500', 'Z q18 if b1500', 'CZ q18 q20 if b1500', 'CZ q18 q21 if b1500', 'CZ q19 q20 if b1500', 'CZ q19 q21 if b1500', 'Z q20 if b1500', 'CZ q20 q34 if b1500', 'Z q21 if b1500', 'CZ q21 q34 if b1500', 'Z q34 if b1500', 'BIT_INVERT b1502 if b638', 'BIT_INVERT b1502 if b324', 'BIT_INVERT b1502', 'BIT_INVERT b315', 'BIT_INVERT b340', 'PUSH_CONDITION if b1502', 'PUSH_CONDITION if b315', 'PUSH_CONDITION if b340', 'BIT_INVERT b1501 if b399', 'POP_CONDITION', 'POP_CONDITION', 'POP_CONDITION', 'BIT_INVERT b340', 'BIT_INVERT b315', 'PUSH_CONDITION if b1501', 'Z q17', 'CZ q17 q18', 'CZ q17 q19', 'CZ q17 q20', 'CZ q18 q20', 'CZ q18 q34', 'CZ q19 q21', 'CZ q19 q34', 'Z q20', 'CZ q20 q21', 'CZ q21 q34', 'Z q34', 'CZ q17 q19 if b324', 'CZ q18 q20 if b324', 'CZ q18 q21 if b324', 'Z q19 if b324', 'CZ q19 q20 if b324', 'CZ q19 q34 if b324', 'Z q17 if b276', 'CZ q17 q18 if b276', 'CZ q17 q19 if b276', 'CZ q17 q34 if b276', 'Z q19 if b276', 'CZ q19 q21 if b276', 'Z q20 if b276', 'CZ q20 q34 if b276', 'Z q17 if b325', 'CZ q17 q21 if b325', 'CZ q17 q34 if b325', 'CZ q18 q19 if b325', 'CZ q18 q20 if b325', 'CZ q18 q34 if b325', 'Z q19 if b325', 'CZ q19 q34 if b325', 'Z q20 if b325', 'CZ q20 q34 if b325', 'POP_CONDITION'], 18301: ['CZ q32 q17 if b1500', 'CZ q32 q21 if b1500', 'CZ q32 q34 if b1500'], 18314: ['CZ q33 q18 if b1500', 'CZ q33 q19 if b1500', 'CZ q33 q20 if b1500', 'CZ q33 q34 if b1500'], 18329: ['CZ q35 q17 if b1500', 'CZ q35 q21 if b1500', 'CZ q35 q34 if b1500'], 18728: ['CZ q32 q17 if b1500', 'CZ q32 q18 if b1500', 'CZ q32 q19 if b1500', 'CZ q32 q21 if b1500', 'PUSH_CONDITION if b1501', 'CZ q32 q18 if b324', 'CZ q32 q19 if b324', 'CZ q32 q21 if b324', 'CZ q32 q18 if b276', 'CZ q32 q21 if b276', 'CZ q32 q21 if b325', 'POP_CONDITION'], 18778: ['CZ q33 q17 if b1500', 'CZ q33 q19 if b1500'], 18806: ['CZ q33 q32 if b1500', 'CZ q33 q34 if b1500', 'PUSH_CONDITION if b1501', 'CZ q33 q18', 'CZ q33 q20', 'CZ q33 q21', 'CZ q33 q18 if b324', 'CZ q33 q19 if b324', 'CZ q33 q20 if b324', 'CZ q33 q21 if b324', 'CZ q33 q32 if b324', 'CZ q33 q17 if b276', 'CZ q33 q19 if b276', 'CZ q33 q34 if b276', 'CZ q33 q35 if b276', 'CZ q33 q17 if b325', 'CZ q33 q19 if b325', 'CZ q33 q34 if b325', 'CZ q33 q35 if b325', 'POP_CONDITION'], 19895: ['CZ q34 q20 if b1500', 'PUSH_CONDITION if b1501', 'CZ q34 q21', 'CZ q34 q33', 'CZ q34 q17 if b324', 'CZ q34 q20 if b324', 'CZ q34 q17 if b276', 'CZ q34 q21 if b276', 'CZ q34 q33 if b276', 'CZ q34 q21 if b325', 'POP_CONDITION'], 19326: ['BIT_INVERT b399 if b1500', 'BIT_INVERT b399 if b1501'], 19927: ['CZ q21 q32 if b1500', 'CZ q21 q32 if b1501'], 20377: ['BIT_INVERT b399 if b1500', 'BIT_INVERT b399 if b1501'], 18741: ['PUSH_CONDITION if b1501', 'CZ q35 q17', 'CZ q35 q21', 'CZ q35 q17 if b324', 'CZ q35 q20 if b324', 'CZ q35 q17 if b276', 'CZ q35 q19 if b276', 'CZ q35 q21 if b276', 'CZ q35 q17 if b325', 'CZ q35 q18 if b325', 'CZ q35 q19 if b325', 'CZ q35 q20 if b325', 'CZ q35 q21 if b325', 'POP_CONDITION'], 19904: ['PUSH_CONDITION if b1501', 'CZ q32 q33 if b324', 'CZ q32 q17 if b276', 'CZ q32 q17 if b325', 'POP_CONDITION']}
# The alternate block includes both the new and old branches, controlled by b1501.
V4_JOINT = ['PUSH_CONDITION if b1501', 'CX q20 q21', 'CX q18 q17', 'CX q20 q17', 'CX q34 q17', 'CCX q21 q17 q33', 'CX q34 q17', 'CX q20 q17', 'CX q18 q17', 'CX q20 q21', 'CZ q33 q32', 'CZ q33 q17 if b276', 'CZ q33 q32 if b276', 'CZ q33 q19 if b325', 'CZ q33 q32 if b325', 'CX q21 q18', 'CX q20 q17', 'CX q34 q17', 'CCX q18 q17 q33', 'CX q34 q17', 'CX q20 q17', 'CX q21 q18', 'CX q20 q33', 'X q20', 'CX q34 q20', 'CX q35 q20', 'CX q32 q20', 'CX q20 q18', 'CX q32 q18', 'CX q35 q18', 'CX q34 q18', 'X q18', 'CX q21 q17', 'CX q34 q17', 'POP_CONDITION', 'BIT_INVERT b1501', 'PUSH_CONDITION if b1501', 'CCX q21 q20 q33', 'CZ q33 q17 if b1500', 'CZ q33 q19 if b1500', 'CZ q16 q33 if b638', 'CZ q17 q33 if b638', 'CZ q18 q33 if b638', 'CZ q19 q33 if b638', 'CZ q17 q33 if b399', 'CZ q18 q33 if b399', 'CZ q32 q33 if b399', 'CZ q34 q33 if b399', 'X q20', 'CX q34 q20', 'CX q35 q20', 'CX q32 q20', 'CX q20 q18', 'CX q32 q18', 'CX q35 q18', 'CX q34 q18', 'X q18', 'CX q21 q17', 'CX q34 q17', 'CZ q33 q20 if b340', 'CZ q32 q33 if b315', 'CZ q33 q15 if b315', 'CZ q32 q33 if b325', 'CZ q33 q16 if b324', 'CZ q32 q33 if b276', 'CZ q33 q19 if b276', 'CZ q33 q34 if b276', 'CCX q18 q17 q33', 'POP_CONDITION', 'BIT_INVERT b1501']


def route_v4(rows):
    """V12 text -> V4 text (cell 22): V3's sign move (b1500) plus the second route (b1501)."""
    assert len(rows) == 32898 and not any("b1500" in s for s in rows)
    assert rows[18295] == "HMR q33 b340" and rows[19326] == "PUSH_CONDITION if b399"
    for word in range(16):
        a, b, c, d = [word >> j & 1 for j in range(4)]
        assert ((a ^ b) & (a ^ c ^ d)) ^ ((a ^ b ^ c) & (a ^ b ^ d)) ^ b == (a & b) ^ (c & d)
    revised = []
    for i, s in enumerate(rows):
        if i == 18777:
            revised.extend(V4_JOINT)
        elif i < 18777 or i >= 18806:
            revised.extend(V4_EDITS.get(i, []))
            revised.append(s)
    assert len(revised) == 33086
    return revised


def check_carries(before, after):
    import itertools
    sig=[11,12,13,14,15,16,17,18,19,20,26,28,32]
    n=1<<len(sig)
    F=(1<<n)-1
    cube={i:F//((1<<(1<<j))+1) for j,i in enumerate(sig)}
    source=[cube.get(i,0) for i in range(36)]
    controls=[112,113,114,115,116,610,542,547,548,549]
    def replay(block,bits):
        flags=dict(bits)
        q=source.copy()
        active=[True]
        sign=0
        paid=0
        for gate in block:
            op,*args=gate
            enabled=active[-1]
            if len(args)>1 and args[-2]=="if":
                enabled=enabled and flags.get(int(args[-1][1:]),0)
                args=args[:-2]
            if op=="PUSH_CONDITION":
                active.append(enabled)
                continue
            if op=="POP_CONDITION":
                active.pop()
                continue
            if not enabled:continue
            w=[int(i[1:]) for i in args]
            if op=="BIT_INVERT":
                flags[w[0]]=1-flags.get(w[0],0)
            elif op=="HMR":
                assert w[1] in (542,547,548,549)
                if bits[w[1]]:sign^=q[w[0]]
                flags[w[1]]=bits[w[1]]
                q[w[0]]=0
            elif op in ("CX","CCX"):
                q[w[-1]]^=q[w[0]] if op=="CX" else q[w[0]]&q[w[1]]
                paid+=int(op=="CCX")
            elif op in ("Z","CZ","CCZ","NEG"):
                term=F
                for i in w:term&=q[i]
                sign^=term
                paid+=int(op=="CCZ")
            else:raise ValueError(op)
        assert len(active)==1
        return q,sign,[flags.get(j,0) for j in (540,541,543,544,546)],paid
    saved=0
    old_block=[x.split() for x in before]
    new_block=[x.split() for x in after]
    for values in itertools.product((0,1),repeat=len(controls)):
        bits=dict(zip(controls,values))
        a=replay(old_block,bits)
        b=replay(new_block,bits)
        assert a[:3]==b[:3]
        assert a[3]-b[3]==int(bits[116]==bits[610] and bits[549])
        saved+=a[3]-b[3]
    assert saved==256
    return dict(data_assignments=n,control_assignments=1024,checks=n*1024,
                mismatched_wires=0,mismatched_signs=0,conditional_gain=saved/1024)


def carry_v5(rows, revised, proof=True):
    """V4 text -> V5 text (cell 24); ``rows`` is the V12 text the offsets refer to. With ``proof`` the 8,192 x 1,024
    local replay (wires, signs, flags, and a saving of one CCZ exactly when m116 = m610 and m549) runs first."""
    assert len(revised) == 33086
    cut = 20273
    original_block = rows[20087:20168]
    assert revised[cut:cut+len(original_block)] == original_block
    assert revised[cut-17:cut] == rows[20070:20087]
    assert not any("b1503" in s for s in revised)
    assert not any("b547" in s for s in revised[cut+len(original_block):])
    def guarded_route(program):
        return ["PUSH_CONDITION if b1503", *program, "POP_CONDITION"]
    selector = ["BIT_INVERT b1503"] + [f"BIT_INVERT b1503 if b{j}" for j in (546, 116, 610)]
    # Keep q25 until q35 is cleared. Calculate the fourth carry straight into the output.
    short_path=(
    rows[20094:20114]+rows[20120:20123]+rows[20126:20129]
    +["CZ q18 q26 if b544","Z q33 if b544","CCX q18 q26 q28"]
    +rows[20115:20117]+["CX q33 q28","CX q19 q28"]
    +[rows[i] for i in (20131,20133,20135)]
    +rows[20145:20152]+rows[19590:19604]
)
    switched = selector + guarded_route(short_path) + ["BIT_INVERT b1503"] + guarded_route(original_block) + ["BIT_INVERT b1503"]
    if proof:
        check_carries(rows[20070:20087] + original_block, rows[20070:20087] + switched)
    out = revised[:cut] + switched + revised[cut+len(original_block):]
    assert len(out) == 33153
    return out


E1073_XZ_SHA = 'c6bef00d80a93d261f6b8716be63f3f1cdfdd4048ca62667eeed1e99d43492de'
E1073_XZ_B64 = (
    '/Td6WFoAAATm1rRGAgAhARQAAAD/5+wJ5JAecbtdAGuUFO1rh1tkn3DoZkrrbJggQtsO6l8mwtbWZ7ua/5LzO9exgMwIihaOWBSq5Fp/eynsv9cxtSKqU8xj'
    'A9qRR5/VCWrTn7cPI0085FIXAPQsTXlp6iwHWgMbG9+V9c1ugpMnVRUSBwD4ohGh+OBcIrVetPrFPd4+kFp/+BZE9Fa04TBHZtYT8QrLIM2MXDwlSHPUo2SH'
    'yNaTJjfoTnezRdgFp7Src4nDPDs8i0XmwkKV8uVaSiaREWB0gRLAKrkOQhvWtwtZMXCXeWXdsyt2ySzFOzwJ4gOrw8CZklE3mXvPoneGvs0/NAFaZGNjDA7V'
    '5CCsmHdStjDwxR9CVTRw7Wu5yO+qCaMUD010jytJIFMy76J/GMhoJMWtpQTTuArkVJTC3S76ATiGdtViIRSr9gGHmAuVRFlHbIF9yC5Y8qA63CGuAFww2nUb'
    '2jMnu0VR6M4yG+wAFH/OUeF3lk0sDWqovFb7ajaFlX52Fb7lsFZYkh/qmFa0A2gXBoAYoIR+NQ9dOlCrwGviMKRTytNr4OBR4tyRUKf1VDVmQrvRu4Ng2PXE'
    'hrOTuFie5k0TiJ+H1F17xwf434NPHGWbxuc5tUy3/ATEmTqVUJvg1wI+s0qHB76PoK16qnh/mxzOQus00ZB7C9tKAeQf5lHZkodILQVq8jkL6gdl9vxiJBmE'
    'pWqlWwy6lNPq4lurRSk4Fy774CGphPt8OhXR2tIjRuQ3xKg4oLHa4LdRTu+iUhcQGGxxAbFMyT/4cIcAhnjyKj0lftL/sCtmqW3DBctGVHAFi9GBYNwkPYzi'
    'AxDAAWCmlbKDs/KelKfzsl6Gs61Q4eMQtvh6O9llc6V6bvebMcMbM3lp4pfIRO9uDWCpByrDyD4RjaToYGReLnWugOH71ZiTNmPyG6YYWtHifc3vbToGLhI9'
    'IPjvVCY4hmENQLQu/HXGpsR9+Zoro5nO2pYzG82zvlNPIZqrN4mOeZszh4tXMWxwdngXdxREaNYxHNvnviidz3uomooKZryPdTN700ThXQDhBiClvmQqqe8O'
    'mf9Glc9ChkLLqc6JdxG0zMTqQb7yZadYM9Q8cUShHU/6i2WW+i2Gp9ibj4+HzGN0fm4039hgCFePZ6ncJNI5aBsqNAy09AOpeYPi1MWBCAHzTDkoXnAGvop8'
    'ghRYmAbzwjk0d8DLEEXU4AXP2HAuGphl/skeCm63fPkQllrBfKzPCgm3/Y4lwDZsSB+ReahgEYoUqb4jItVKJAliWrohyczOa1QGuunXH75K50y0qeJkLQJ6'
    '8UgBBTZmymSVtHbSlWyZCeBilWh4IdX/m/Y4aDCbeYJmupUufQX8eaFc4UZ+mM7RfZpZYhBG6ahrOVmjTsCqeymtkjxgbT8BmO10ti0SUiOT48m+hpkgLwpf'
    'RW7h6+X9skij5758uZZ6SnLtEBczYSSxp0GdHSQaMkzeLPgNcMHMaAlGuLhRTqcvS76Y8Vcl4PVmLhizr28Kn+eWtXm1LqvK4d/s8y9CI+B5nhb+8n4fJ32I'
    'OiGBz3ArvD7MjNGFb8SigVkjIWgcmRn9Sr6JFMHT7lYAgZYqvxMenWSO4u1AWBMQwk6C0P27Hu1D5zO4Pquz8/9FmK0cHsZkoOZbHjf8SnsSgTlu9E1RVlsv'
    'lZb+teOtCRQ4Nc+WvkiKQAEFdG6JrCgKCHTY84nesT24yUH+Wa0qglIdEMZXa4e8xTRa9kXvCM5nsD6XnAeo6BNCYI+YECQGlASKcQ95oJ5Hr6/uiPZRj661'
    '9TqkANxwxfTA0F8VyutIB86GhCW2ZgQoI6DJtYcbmgtaQnee/aQQ7DdCq4KEQsUr2ViDS20BUYkfdyEwI4sK+EYef0Vs6WDk+wo3zNwX5d1l4or+5aI/TGNC'
    'hQ2sPdhGT8c6grjIUWjlDv+9ME7xI79y62HgV+bYESUXcc7q2PvT6LVHIGoyxW9pUotWqk4pASHJX3vzwZvXzz/Jxfbc2GbLODHqwPC8A9cIsXRAudd2YgVj'
    '1CZwfapb0sheCdccubZczIxKZ9tewawQk4Y3Ljne5az+msjYaMxcCWrqpRniDn2M8HSj6kv8yu8hE1JvUhRH/MPz28YpaQ0qZKuLa8aAKqg9BpLMGYgc3j5Z'
    'h+bO1ZKxiG/kf+iUcFPtkl70QImnLOr3wtGZONG5uh23uEIoOzyttsguSGwaPtZlrPki+zKFw+rrbzQsyCwmxaDU5Ry1StaDNF9gDRc0TWpUND00/Pq4iTc2'
    'OaiLBpm+KDT7HpPnPItjZGIvhDXJS17lH8sP+IJajYQdPp8uWHEKGbsKSBqaX2OuUj7j5qh2u20HRJbXMrpOLJFj/vyic0c1A0vG35crtseQVPdzhDS0ZfWf'
    '0BcUx8BCRvgRNJFnAipz8lQqX8GspIUGA9Wx3QPinfs6j6/O4AT34ojk+anvCDJurxuxOohm1Q5lQ/UJ26TbZ8SSivRu4s0G8/l/wSNMqUjp8xcUhyH83nXo'
    'VeTQkp09+Ue5x/fs1t2EhEVC4RIV8yvEZhkD3nPxcbkOpJbK1EEmNeMaeGTU/6aLbU7AeG4pXgPdKTQ9yWIfPQdfezhdJbMTQox8pbL1ssJbcbUBDc8oQU0t'
    '+/uCZDlK79+IKuHSnn1AmGmnqFn7Yd0DS29ny0K/eL0tHv8HiOZ5c7yy3ugiiZpwEzfPQi+WksCReQ9aHvhJknZ/n+Q1DwNwKDTuYa8GzmKM5vA7einW2VJ8'
    'RyTqgB/Z8DOE2x8AQUvkTplMuoTLY6uC7PwRmEVi9qdtLtWN/7cDurnDKhwYsW8QE0xGcUcqFVn9mJ0CrEWywlunBdzf6WVmsoczh4yLZl11xJenwGrYlOuF'
    'SFmSee9bkdwRfkMvqzOM7Ax3EMRNE0SFGhrIvUc7AXXGLvfyfXfxnCDKFZdOXlkTC4rXqrFERICd9z7pMJ2B+16KLCCSs+upOzpSxf3O3LZhzSSR71e9tZMA'
    'j/APvyewnxr/8N741fWVxgpQb2DveobbC28pMTrqYFPJOXH5q4teYfWLkZ4NwxYU0TrA5E9uddluNUFQhRuhmCYTpfkG7P780FGpMLZ94u2OXrJ1YQ+gNRj8'
    'xA8DPUyllOe3ndA/rXAYrkQwTYOwF/ycUaofjwjIEc3Lx9u9QsqCkzOeaTxH3yLVS/XIdw+g+mrubJ46xez/1Hy/cO9y5zBFJUiAd5gULpbn5sog9Xj3w//A'
    '83KPqDnK1yBePwX98m3TazePzm5FIJP+ZZIeUro3V8pfRbnMuzDnhJJpbmBWY3XsnlmYLS87Mvovmo9xNMUppIcq8vEbsAkY4hbW57mSz9egTN2GfIz8FtA2'
    'WAd1vuyZTYUygxTjsFN1hfTfkilmQWAKhTd5kY3n05j4gyWBtxYvg5RoBVGWkzpoKzzQ/FLSnWveocCjWO7nTdZN/uGR2rqDcj3cBAlI9c8k0Ez5uXuQaxiI'
    'eXMhHoxOX5NaDS0ZhTCmq/QRsaFUfSRfjayg4Y/klHuK7r0OpHO3J+sNk7bNrEB+xaZvgqjTbMnlKGihFPIKmhtCysM31+pgkSu1JvNkxN8ZGH8eVj6tifz1'
    'bKZ/xo9VP1WBpupr45LEEmLiyzJtflOKkxx30BnYvciYJqDx62L1+/XaKhfWLhe+fmVLhxpf0PrxI+QRwr5IRbt+L16zo5b0FPRbxpKzATQHmO9NGGOHZfV/'
    'jacyUnrumliDwysg3uK6mNSIc+4cE8aJ00bqNLqXEV16cSzzBwGl6BncjLYbC9A9CERBX3H3KJRBM4QjmmW8o/50g450TKAFE96+Aq79N/g1KR9M1Lpl6mGl'
    'WLnobV4xxXnMD6aJ64171xovHLinxdTQTu62odtESFVts9ItBE0Qqig4MnGqpvO1gYrMhgWeqn0uUdyezvkNCDIiuHEk/PpY3Z7joIhjX5D5CK4NRpwxJU4T'
    'nGesv76QHDlFUi8zd86cjNZN0ir4atgfLXryGhE7szSR3q6IxpcaJOdobCH/HKGuU6WLFSCy1+GqxDZv/sQYdSLRg7rVpFbOmgrLAkOUsAeNvduxDmY2IdhP'
    'TvwZ1XSjsH2YxA5LE3JNV8uTYmQvpduL0eVFIOziL/CQvqBPFlrBmH4KBSmlWqWZ002xMBR5yOA58uGa3FoUHaayjo+hCTV2f871b5vnDQp1cAaw20Gl4IZt'
    'cfXe1GaNdMCUR3J8DcJiIVRnksZIa3nDz/tkKRxvWbNl93lsFbVEol23v3dC6vWCFpECTrGAvUkNfIzWJ1rTACIKmxDqDYt0ciQMK9fnlHkq7GGe0jWdqhUW'
    'SyNgLePOEcWPmYEZ/ubakSkz8cMrOKZNpX07MiLXXw3TOah3nghMjAVUD5g8Jv+DN3RSWieFtK5onTYc4e0drvUlqc6EMNAf/f8AqOE0XqIFlvCcQl5QGRqr'
    'WL+CuxNMU20xrbsJadZu2uQftUHG1qAz9yL72pH2Fojyi4ZpGrEGij3tsFm1Gwi05P8ePno5rybBBBADZrj6Aql+7IqjOxXn8GIbGILy5v3l9su9gA/MlxfN'
    'cxuG75CdbT4fQQ81k4nUObFhMC3CkDDUcOD49/RcHNugUm6r0mOXtKRu9m0EP+CBE1gnKLd+4YgzSK08ycLRzgRnNy8R/4dzRxDhROf6cA3GdGodaMcyF28z'
    'K/YmtX8c6awDqdlPtd6RYoATo1xYmMQW+H5gAN5OZY1/E8t3T2tx8ZefgBE617gKHREjAqvtUTumCxODQteGA/8EA3y7IGEvQwGfot/sXRoRfbNqg8bmtP4C'
    'tZEy+saNq0sLIb8IFGDB/XlyNiSpxjStAVEEu0HvPNID/W9+GoCFXL/ZRX251XrlbTFYqYMBQ7h74MdMrzXnBTuqLHtk/f0xzmGukpsBQjINqIVI+EE00yPj'
    'XfuabjKCrtPhd8XokFX6WXp+CxWmDf9n4ats/dChUXc/HTFwYaJzSugMp4PJXvvhloRfaOb7VIxtnBWkZQCQ3kq7wAa/Nk1LPtM8fSPQj6dcghX8GJ+oqyhU'
    'NlOIUh94upkYMUhTLqcNxWpSLerUyE0/MDjH+kbyE7SxwPXd022nawvZhMtr2nKDf46mII7uv2WDL66NXhObAr0O4ZAnvbomBM73yuj7LuBobdU2V4tftLPZ'
    '/RAqUkq4SAasDoU21V9n0jO25DoILj4VxPmbtg9Ak2nm7dTb9FCA77gsS6x08qJmzKnGtCzCPd05UkdUZrSn833T3Wakiabe1alLOMf3Apo9gDe9SCXW7X1v'
    'gqh1mp70gITwJShObvP0747xatHw5zG4y8Nm/+xAdsUFGYNzgyRTdjA3QLD0MLpUTniLeha7Pi/rGb9N81PKyYpnHQyNr87HQWMqMrMhgwtxKmSS1zGIeuP+'
    'nz0im2sphz/ay+luarJciwsvcgLKt++dn4X4DZNxx6Er3QEK6e9yzODhOnvL2qPFdLqrcrTWJh07IIQGxdJr+22260RI8JH5TcbwJ9ZsRz7Rh7Pp6MzbkQ9K'
    '155UqmUW/vlBOcNmKE0MP9/nkhNKwaCiPTzj+dh0rl3hFh8TGHtLcBHN6Z/4URaGwwqx7/Os54mavrPKdYf3SB/SZg0eRqEo8PtNaWLJG+lcSm9UACdTEzXC'
    'b2zWz1+NJYUkS3R9c++xRpsGkZjSdpB4R/qr+WW7yGxJ6Jb1yuQ5G4+zB4byDqpZdtCmWtCMJ6xylHVIglrKPuA4F3F70X+dzBVCWQzKh/Yb8Tb70NPeprBW'
    'ytJIqJFqIKwldUJt+zAR30MdSwkYqXx1PCnMWFIc01qHeWUQZVbvS6LgFSkKfsooyMmQrMk6Jlox6sVlh133SHDooxYX78wXKW6fC2oQjFkaLB9pVT7o2XOo'
    '6pMGp12cbROteWFRdWiBUrNm9UjpXHNB68OJ6i/LoABpTM2evi5kLEzOH9YZYvWQaqXIdtp4M5c9zWSJhxjpaqCJQAPbmlsLIsHwoQbGWQHpFqgz/MHVn0UD'
    'fw2+ZwwxuTsJ8O0Rte1xCKIwkulqt4/BM0OkDqGn31UBDGxgT394o6HfFgpc1SgTicIuWAXz0f7rD3zk9zC53zS301pWXN0KwwN8ojuoJNa8ZMCHNBQ3wFmZ'
    '7HXs5G8E51uDHT85SxmLoTnFQ6kxqjnYYrFjaeda7b64uxbpnaK1xiyXayofEh/UzVVYuQt6Dno3omxu/CrH9beuw6Vrg03nk7P5z9ecNyzWIEBPlSfwhjaS'
    'Ier90NGT7CVHgPnfeVkbm9RPHyLiB2HuKZJVGrOWkOFcf5OndhGI7Kw0Q1t0fJE0R2Ry43LTt/i/KTOp7yuHGMS7eqT3da1Vi5o9VIT/ICh/5mqEa+NTZe1P'
    'XYtgc8VWE23HvSLc455BgCC7bLe9z5pgaLq38l3lTOq/zc8KiDIjkq4eJtRm/VMIJDu2SoaDirzg7MFV3MsWnL+v4tbxMqQDPhn/yGIhiZPtA5UMxUkDjWpH'
    '84b4wNqUjlViB2OhMh9e4ZnXNtkCKPMsi1fZ/n7UJB5nJzj+GADo/WiCZhY5hYI2GEGemAeaSIIJu5nUIqY9tFCJOg8XjciS6oQZsBejISBKcYTA+DzjYn/B'
    '9sHAzHJo81wre+5c/kpr2+vYsMcMaeITBJsf6BzqxPvPl9qmJgGlpYI5POOhfL3/ASctoILw78TcdzFal6DiiPAVpq4bFM8fH1VdORxVBM/f/P3FGZS1ovEZ'
    'JkwRye2jOM+cGU/HlD9N8pyk/0BSpgob1aC1YW+zUtrM0uyLXe9sm/5mqHnMqEcGbz7WXckUd8xS7FluTWqPLOtGfqSc4STz4Qn2xqBCgCSOybOU1b9yVDvj'
    'hxg2VxjRDGtuzffiUlZlUhJ+cqQ38smPgLl5pSFC/qKaDmzW20fGBZjFvK8X3C9a2RcSZDBdVTQLmYqh6+qGZre97Xnd5ItwB2SP7ogcGl5Hl17Poq2h1oyW'
    '4deGaWI/DnP6/jUaJy5tjvYofE1agWksUIoZSl78UluDiHYCYjIA5/Io+sCu6XAIT5blnEbTtCpLwm8VM2+KPFNNOVybqQcMLv3Mhc8cKI+CicenQNEDPurE'
    'JoLZH+WZBF5cmQTJ9JlpRpuScF7+o8LuIUgSeVRnyb1lWFkjWLu45Qceog2uwyuV2wRQWLw/xEC05WorgDonGJdLM+GocKn+E3bjRD1VrlMuGaEEJpHOnhQP'
    'DqhLMz88oYiPgs+zkgXV9BKXqj4yVnjMAKUIHQRPZMjQet2917rYYVO4PY5SqEf0e1NWGXoxYQWkjxoFqQ/Xc7YCYQ7ZCT8/A8tLQZPdG9J9sDFnpTPgigfN'
    'vGTkTs6WyVrO1H8T4rWyAV1VnyZYLsgaN8nl5lH7sJxK8MKrEbOD28MFR4Ea7ujpiZ6DmIX7Y21/xbV4jnNBnP27qTcqSN8TBDNyoFY54kcbwgLOes4/gDBJ'
    'ot76jxXZSlwh7veLzbu0tjcwyFS00X+cHbgKvhAyBPlrWKGgZEUaLMoGZ2ZpRUm2IMCtSytI17xrP5ebD9QavETtXoE29wRC7lY+IWIUPXeXdO9SLB4XxWEP'
    'zM/WnTaYnsGlQ7c0TzYdwcTUjjS0IJRQxL20EByIjYCCqRMCq+FMdxikRqK0cVoHUGZBb+sVCjBAaG1tnUGmLtubSRlgLMa+FbQAkpL3bWeZm8mfZT+cUCva'
    'W1RgNoMNGV1OPOaDsCZ24q1ENbnwNnBM7YNtgPD3MUh/dUBU3JvNurMOW9Ikhgq0+6nrVdl832ebsmLbfp8NakX4qX4EF1M6hYKskDp/sOE3fXqcz0JN3LEn'
    'iCGD7vKZ/mgEI+b0IOd/eYiZ+HGApE5T2FR346/jVUOzrigRPFvo/KsNHI2iHemFtcqDzyH43lD8QfvrY85TpvnKP0l2Hs/XyMFjyjGdjN+c2CJbBjzlXSqz'
    'HBa5gG8HXLDB9ub9EjALM00iQOLbET36TwvNw8fpFqd2eK9oRE8Enw8ho4Jgub87ht3buayni10ACxYzXG4Se30buARUaTnt0W4O6klOJ9/PITkX9F7/CwbD'
    'rmQN2PpXrJ6K1YaBuLfOmqxsgWVoqWLsmdyKUPIxFsYmKA28TBDqYz4oHwye9Vxe2lM0Zcn3tlVkviaxOufhrkhxDS5v4MdXHjBaTwhmdp9BqfxqVLl6Oers'
    'LM256XMPP/C8PhKqRVzf3NxkW7mloUq6GfcrmvMD6MTd922FghwqHZWxBc9Yd1QNdp579mn3EgeTcyHCYVzps+NhmnN0/RKBqd77wWyjhX8JG8FD4XvkHZdP'
    '/nuWolTwiPQJmBGKUuCByFzx1zyBJZx6zjIKbJuicQp2aXy9NYfidCQmdkfOBT/P1/vNm23fKx8WvuxGMvaRJuVYEgn4Z1KhihWrI61tVTOqHs0fruHqoGtc'
    'wlVd02RrGgwwxv3X9Xhqs608fUFuL73+G6Cu6x0QKk6NuMJqz3pmELLUgy1fkWOJAGVO9hiiR60uIU+cqFTgNcTbgmOIR6PX0Pla0puNoVG5vPrs2221hsG3'
    'MR2z5lwt1mS34Cm9FXAHb3tzlZh6j3Zvj39JRIHfMKzp8phEPWj+Meg/NfpuDF2f5PAZEiwLQyz7BkrWXbMO5gKTJ1Egb9oDwdkHD4aYXmca5CVfZzE1AWdC'
    'dmTUK0W7Mt/5Oc+CSWvCbT3tvwm1UhxVB3rluvYrIVThQnCo4LEDkQm8lzzK/Yb6fnWk8eDv4KPeA2ggFaiPkO2hB14F39HMaKimt2iF3HRPjcP+E3qCLQJ9'
    'GMW9gD8BbogsdTME5GNKJGqUQ40mFdm+XeF5mNs/X6PZ790t1hgcY8/Dkt3I7ZlaqATxuuC96ZqeCotqoWLpUZtK7oS3EAh9m3dRFWuAXgvjyu2zeKEoWWog'
    'GrYFRl+ebBo5uxBM7e584PTJRElSV53VPdHEq1biKVzI86mS98j3tsejbezp6XJsSbM/xVSgIhR7IYgUYkAp65ySGZFXm3UXGBRGbUtF2OSwcfVGWUWxs1fh'
    '1sHN3aq7u3wix77OAFHW5gwpSB7bhBIVhexbmCX9VXwSHTUvDQSA4ERYJg21PUisZSd9BO3Fnf5PrS1/R3CLOdoLZmh/Y6Reh0JtsYrRrA/U2MCJtiWeiB4v'
    'k1JQTJmEB8TyJ1UHzt4GPNZ+NzJwI11VvOASYznZ1kmKda+/FpMEBO4HP61XfMKaJzXqZOIeBVnh4kRaP7Q16Bv7q65I8ygG0SRaG9hVeP2/dZVgCFkA5O8a'
    'XnS9dz4ZFI5WAaZrSk58aOtTDdD0lCpPokTqNg5AXw0lNX/j67a335aCxIFk0Sh3vCquCbYJ1vVfIrsEpOeG5F2Z0T9uC6o3qKd/CB9TwpMRU7+O9OmPKNOQ'
    'TD4GmQQVcPEtXXamTLI+s7fcLSW9LuqtZMs05OSSmzvYAHbXdNOUYaNWF05IkmfdCwGWQyIN36s8+0cRWvgeHv4V8E16ZasO1Qud+9v2DGpxzb1gLcGhM0Vk'
    '7r/AQoYUDN5Z2gnJkG0TSFBaFK4BiYes+XkavQj2eACrtOUR1n2G7vgPh9QhBZz8iaPbgQUpOz5uiPAZweBdo8Hs/l+YWE1fjVQ8/QEtXQO5BVpYQplDyHAr'
    'QSsFovMmcMYckz54ddkRR72fKai5Pf7VsnUMq5clOx1TbjF/XHPECKg7HvNEHLYfNihvGZue/WGNUvpcsEQS3+NhGjJLb3hli6qR9ngdKJuYfJ5TP8twmhwX'
    'XE8LLWAWNndnG0NHYgGlM7wp5G0qbmAfoIVozC52z4FIrZh1itzu/hJvmER6Fkk3FlCk90hOGYmCfwCxovEeN9/XMvkDKd6UzxhIzLLOY2TXNGjCYTquQAcC'
    'R0VJblu0oBrii1M9h/amsLoYQl8H74b+QpcEDcaVI0y1PTgqoKvwoQ10necnKxHvo49wYr7BbAUiqsTGdrcM0qUQhha+61mI3we7fJVWQ4wtZcDI+ZICi0AD'
    'Zad8RJuVuSNUk3f/640Lv00M/Ad52XUtGOWCGvRNaDvYG7PYHLTX9hU0aQwnLGZIZBFjEHZuZOdTbe7hQuUOq3zIa3ujrdIQKMpfAkYVV0gEwkevlXTqhCeQ'
    'qVHv0WUpEDsHgsT390LgnpMNxKJtF8drUeR4NB+6Y9cpKgkbZFu3Vty9ST2XjyfEi01hhjcBqXwq+xcwy5XTIx4La77YmIHOWV16PCNwpzg+vKNo67qBGCFE'
    'eZ+hp2JZTZRiwPst7Ruv47qzxhQ9weHRwplFpyJTAP0jXJ2hH8XH8R3bZR1AzkLMixHqcsCuySCRS3odT/jNqQa14k+z5YMAACXrLyc3L73VoxJiLr/OqXRA'
    'ARuvM5qpYspnRkfgenXbNZAJ8noDP9eC8cdQH8nqh6WbEl5Rt5PGoA31w820W2TJXYGbRN3UlbuyMHLFi+pDokPFTycAQ9px7exX+sjhh4rxBcNUxud5AjEY'
    'ie17FVgx2CVWQ3tdZGNPP6di3of/KdtI1eevvG82mQsAMxwgcA/FGhueupFmMcAFeXB2gE830pPzSBg1npur+Hh2qQt6rN+1MkJMBG5S9fRzNpzOr6FAyxuS'
    'TkD5v9mxur7ijN99rw3kJoiE4crlGT053PPpSdIFRxmGj1yjbmD5ue1OUHtxXKfA3KR4rXQvCwtLYvNhTJmN3jbdelboxBjQTO/rO38eJN5KWwSKDlM/1u4t'
    'g4ixwByneSe968JfUZWveFyuuZlEaQYOEqjXtKk9N2qjblzaqI1GZRS91QUGinPC6wsFLvOp+D7TDvfQltCqdzYOsX8E1o8DxytKX+3Z4ioQKDDeceJZAZZD'
    'yCnPoAGcb9Gd18EQFVIvA4Vp7gJNj5IRi9kJKYmhaZtz4i7/2b/Z2IFOJz/dNLuo7YDmOnv2lnAAksmgj0S288w/aBU6c3R00Wwdgy5832BZDvO3Jwc3TnTG'
    'yizMba4rFfZKR7Yb5oLOaiAatSumnutBnGdsU5+FoonRvSOrBx23HjulbWbnsTJxFrX0gk3+zXEfOq7zLJfxjKfyTyxARixS0CwZtwYlTmmcdYKzLjGhkOHo'
    '+1+YGohLuxcGdxEluTOI8HkHamZw03JNxGQapCmECJIzVU/ga1AdLu5qd3STO6s8wUMs9+1mhUDMkzczpvNjRqSdLF8SEnWVbXMJIK1UjJp3xXZ0JWTyFdDf'
    '4qCZg4ze8MltJGTb/EjH5xMMgCjkxNJU1fmZPXJ8egqj4CkWPhpuj0bigtRHtnZ4LA3e2dECOz7zM+TQuvYU3Pcmk012UMeTZLhwZTrdztwT4PwJPOoLZtY2'
    '4uyLlqAW7mawmI2zUqJ5RKq9TOFwBjHK0Aojx6rc7tiIeS6hA8s7ejnUVExrZSC9xlJVu7l8Uv83n7eGHd99lCRKMmfYNQ4kWOZIoItUwj14V9i2rerv4Ous'
    'YN42wXVMk6veyCGBboNXM05zx14J6AaOqVEgU91BIFVKuOn7UAYU14gwVJWhaKH2Gv5VNxA4wF3o/sfqBhhQiYsb+kL6oTB2iERHmNlTRXlyzp0TCNDjSPlC'
    'PGVx5//9+g1ODnk3V5i4voeNFX02OUQEUqj70M9ZSxzzNdZFFXzhcbLez1XkRP+UXtFoX3+XsiXV3Zep5gKguaTaTZwqC5fBk3yrn3YJi+SGBRGCwCsj8whR'
    'WIMnU5tFFoVmR/McssN1HOsq7DvkaTHeFccYoTvkh/YpMkngi2AVgNpSK/TMXQQX/QGkJdEIQJwVMIxqOKxh/fK45cTgHN6OfpSMXswjC9CsWVsUdpoRc+Br'
    'd7l0ov252q6kk75trQW4M3E54Ho0+2kl2oxtVE6lHIE+2vrOUBGv3TOBJ2N52qdluGbEqDPUQfoyf4bqNU4UMsOJ20mUAzE/I5ER8tAtCIBObwZABrKfDriv'
    '/Af3bHAtMMC/NRjstRY9LZrExZDT/DHD3YqD+Vr97inXVB8HYMfXm/SCv7VNXe9B1gTqMo106ghuDgFJlXcNW7RlUSWr+yFHMYStwCOT12bRD4znOpFxg2lv'
    'DddI6lpENy1aKWFATlUkN5fFk1UC6uoD80kbQchE9eh7RrWsyLSqUreBGWVPbI6eNHjZlJ/64rhanLg0+e3gde1ZeyryHwr2XIkBDBJjl1aHCDdopr0mdFUI'
    'XShdVTYLZY31bKLZ2+HNDDrr0Dw7fFM4MqHYYY/LUx6b15MWEuVtrJpex/f8mKeaWNJQ4KVFIzL1vBhz/ERXUHmPUr+ySFCQgtQp9jq1K/RWt2gFJmbhxN5g'
    'PnLIpdoYACaemepy4EoLjijMdv4wQ9jcldZ0U+ay5LCSEPMwHahSc3yKEmpBV52uwlrjXBXEmYaqEjyKpFD0peGe2RGqt5CuPyAW6beVy36sUI8F0vFTO7Sx'
    'aBY7qSzjswGrXwlxZyPDN34uRlluC4ofimX548nWJL4Jm3zLe+6bMuh2hSGmf7pTugFL2qjdcernso8lJK65aOS67tmZwtHgu3f8adQxaYBpQeI0oaTs9tlX'
    'De5g3rczbettIgIMOAMbnGck6HAK8jg+VgxeyeEd4u2TgMmt4H5FOIQNEAcEmd+CmeLQju/LOgVsBl1b1ZHWBLtmbW+e5tvLpdRFCJ3QmGgKZuYFEI2cIwQm'
    '/vCbrf/fNh6YXNM5CVkhGeI+wPoKgCL5qxEhTFYKbYkAC7C42YhyNUoPmnvUMNiu1me+tcJyqgs+7CQ+496j52alN2oFXxZH/4ItDeXA1XuD2w088QjJx3nd'
    'bIUaNwoeQVsCzwXtzJSLcMKwFMCqo2iJFZRP3Lh5HaIQ6eKCBTsos2LB+8eBcAyoE1IY2s6ToOPkrz9PUPfG0iA3AhYWEqA/Ytz054VCo61WkDqxfBJbubos'
    'dLUfaIFvcJG28dr5AXj/On6KZeA6tmVHjGVXTQ7Z75RD+w7ZVWYHb8duqFifBdp6Lpo1cCCxyYbSuK8p/ckeImIH5TMmLizN7w2ldYdFGI9afa6WgqS9ilZ3'
    'sbMnUcy6GR2XgNO2vKajSE/c6O8PwfgZfjDk062D+LKfrG92xOSCdBspgFJegAmMlf7WsdXZXocgZdGZ56hmhFevbtV2JbxvKEFZI5kLeC7MwZZNYGG/afSR'
    'JeDOHm9FI3AXvQ8ALmw/oCN8JmJbR1t4f7ixlJ0rx1oLyBvMyBpq3efPLBSI1JQx/DiTHkmJsvyAi9mViRQz3WXjmc2gH24K5gtS0CU0J2ZS6SYstymu6mNS'
    'oesVkciMae7OM1GK2M1biE1x41GViaIgTy8Srpjh1rr2clhstVVxgxOdGKLEOcYnpamLGahD7xhQ3qqplCNklRIIHm984cUNJZ/MVxLKtpBNnMx7cJHe89Z4'
    '+WAxvgqP2B4KNuNBeLjg4Ei6w6pOp39FnuMjtRRLBObP7Xx/8F6zv+vxevPzasBpZv9CRERFG5X3x6l9MNUq4nD+2MYNWG4H59b3jChEom8zl14AGsliQMTB'
    '9OItlkptyBisKbzpP/yCIOTR0DQuTR5uySJE7vEMsD3iqLWEdsy8PluvyTYvXh/wj5bP8RtgmOP0nAsxhmt3F6/OV5cT6u40mnSyoLnKU/QqBd4Bnn2C3145'
    '2mwBkVrGl+kTLRQ50UwSyneKup9Qqdg+xRriZbbdM7t+lHHTT+zStAbYlh9A0saHkZrrQ34s+/qAX+gri4OqtgG8uKz3zwkWVnvQh+i12bOMeyXWo8siaB8R'
    'XyoZI+fB5FYZHyVMYfLNNTr6k8u5ws0aCPxF2mRBGorqU8XKFtgc+6S7xkGZNI5nFon4LmYRofifLspWC8ZOslBynfA/HpP/Rncdf2AZuUqNaNpLleQuv8kn'
    'SdIkRkrkD0GwIoeBJqnhYrDa5zbHFQudO8w44sLaJ61fnLPRUsl15RPpkLXUVLj24Z+Hp2anWWqoTsUhom6HWRh8DCXjHfoz7+1IoEWaolnoZoQeTa1fRQ6c'
    'Q/BAVIP0wmPIsu/+7b55xjDGjpTpXHIB5skAwrTnxoG6Hqe/+G8xyZ+4n5xvm+gRH3s+uJl8bAkw5moArMSU20c5vtng1ervB3NqCp+EaPidbo4vPQFPi7Zs'
    'aGLnPkk7Wq7jnvB0kBPonSSKrDoP9892J+wdg1ay8tToKG7YcTLGQIE2z5MZ0n+mudY05pvmwRWqeiSShU38W9j8MtffvsvReBa/YTpVx5fOLlmvmYKWffo+'
    '/Tc/x/KOfyKtyoDKRPYlvKBWk47ebspZ1NXRVehsCkdQTahYDkHriMg7aGwvwSw33+1RWM8RtSe7bI8uOXuLIGAEfkoIfDKBnKNvxGJaoYn5Me1VcM2YavkM'
    'A4F3YuIkyWY/4BDI7gR+IOHsI83iO65751VXJlttWyaWhA1GpunxhdG1E6LV9ct1sxiUft9yLyBZOe/Rr6+H1JouEatmvKpGQVb+Eo5m2kW6VZMToBu6lQIF'
    'MSxMvl9jli9h9vaHwn1Q9fhoCYUoweQl7U+I3MOuCrl/olgH9bwObtO5884d+eH+ZColxt4mTbrvzAj12ZkPJ0NHHNA1YmvlcV97z2vW8gS78AP7xsllQ4eO'
    'x4owQMHLxYrcOg8g3b32Am1P4pmA6uUqLzsUrbEV8oLG6VmtaSmp1Q/bvvkPBJLpFzH/BlME4zeFRrFQNhy+txQqEOTDSVjq6s8ZweARpxVaRSwbqwDiJvBP'
    '8YSKKo6HgCY5oMDZVEHQZHYYBGCO9nl/VyRgQhJahP2L3HsoeCQX/yEYEX4CSfHjkky6naufvKtF7FuoBlApmlYi+yGU8WtWG0meQSOBXGYgcyT9ZRCa1Gc+'
    'c7NXDMcIQdhWXFuVJCSTh+EL+W0Eg5v1bPX6UH8pJHvM4ByZxM7rQZfEVyvlGUeWDgwBR0lki7qJoxPFaZDXghTup/8dvyYJ+lHcbgx9TLssUZmQWh0nsy7l'
    'iLlwpLci7KQ2tAKnvMgJeXJPFeK74wr5lxrG1C2cMvMQSBxIITRPjOysGJXHVY3nSWUMaY7MfFjcdPcEVD6IIW64RlqZviC/9ArC7ZOiC15N27pKuuw48uMr'
    '1zSX0pIdWViyXly33/nrz/9S2d9Hod2qihQY9MIg/LGLq3XlKBWmbFN0oQRzGhK5YW++IzpCaWbk0RC/mhsqM/jDlWFfubbd6f560KtwX67T2PZMCQpk7um8'
    'HYQ5HYUzR5qH6xg99fXnMFRo2CNIDjtcGyiD6yVnYFOHplcwR4SqffGD2S/OAyjrlAsPVfzofkR5fW1f6Z8UtlhGC2k00lw7eH2ll533nTniJYbTvfZXdxro'
    'nhmrHzteljOCo5V0MFtRRhgsz0I4Ws80rXcPvpO/FRywZJe86m0vdznlaDVZSllA6yj6aTlJnAu/eSDX7YsgtreiNFW9tKD+X1pKw6I4xrPaz7DGBcVcoCAe'
    'daP7q0jPGbWNkSPgfecM48kWt9IWPbeQK490KUcm2UUHp+L3y0erNqTkQQKuyl04vQN6E2LLdLdBTOTGKKGOwuTSONPU+/Lu4FsSVnPKh9E5Cr1AePK96bqD'
    'OZ2InHKpMv5EpA3RzxQDwPpJXZm6uGmjw1aNwkLDpTktty+BMHYgh6NU5Z81c4zPnbyY8LfYK6sPt4VCvQwI4XQEA2RcCcG7R43yRTGQfw+veIjQwyt+CvtH'
    'sW8GTnP3G2NsGuq3x1x18Zk/mlQcUmJmCx46MU1LpHtPP6yPgAfH1at4nU79m3c3Z9uSAUPA3SE+FyRgWc3hTJBITjEuoDeeI7tdCAbNLELwTqzcE5wdXeWw'
    'rmp6XZ+on39SunJkEmmsZyLExeoj/VLHEHa82l4hie10bXEfB62CiyYFafgzTKhhEpGFsgGuZa+b6QcnyT6V+kd2fos/xZB6bqrddkCGk2gUeg8rM8oZhQkX'
    'irkuMHSfWKsodurjopOCt1zUc2KhxYNAcGVTVY0sxhe2Od9cnpTWfrm+c8P1wsFZfYCPOfUOgTDvS0kSO9IgnY6GQXvBq9KPtE48DwyUkV5m2LR1HkC+4gdd'
    'eNya1G4BhkvfYPtfEBtBubDJg5H/+gBM8sZzEe9Dl9P6qhc45lpnViC+EhNYd3ZZ8KS21OmdVL2JvKnWYC7EV4oNCOF/ZZrOPpK6bBrt/Zs4jikGuYYVMUFe'
    '/n4J1Kow3eSdsfF4AnhBmxPg9OkdbDKIrkMlDH7sHBkPXuLfy+wQjTzhmpNg2yjUWUV9cZEOz2vt6yKRO/6U4Svue7EHJb6k3uPcBIkjUe36vjB5mugMzAe7'
    'RhU7Khm90uqSQ0aya0eeOAwyjHBtS2ep/750txFArkZaoyuVMljhkFn74lyqU97WyWF8+WSuJHZPNzqjRUxGSEd+IOMoiSgT2zbibStsiNrenY2rdq6K/Snk'
    'gmZCdBXSTQuVqghmHgqoXg3Ma/S2vWu0qQQbOXQyBQa7jqQamrW6GG2CfT52Asl8p+2DB+zcAvpfrBYrqwpK/5dIaspsjsXxqlPraMc10cW+SObSqUSm4whA'
    'n9hkwebQSQVoNgvGPncb+64U0rvS3KBhvtHdv2EvjmajDE/owzj9vVgbg9+Z73jfzrMP0p7xUf/fKuvwZWtX9xH6sKRyBifPv3XiMVDNBprLjOeH3Y3U1xNC'
    'WGsHZ4No8GjySG848Ah6crWY+XOSuBzpPo4QarQVjOU0hFSobyRV6SfDgg9gYteBo9WV/qhTBG9eNFaF9xN0yNcASJBjOsqAOHM9jM7Jt5zPehxH8bC9aUY5'
    'F42bvExe44fImFn7IxqgbFQXfsgesdoJVbeo8RLgh/DX1qp8A+xecPb1ZoVRLDy8sO9AYkrBcu6LRWrXZCHzF0/Ogsf64ho/2q6SgI5GRLmkA3k+e3jijY/u'
    'VckwhH5LFRae2oIyixfLzhOb/JTynGH9+wOxEvhNOzdP5tj2pvGmOTiaZWvuE7bKEEF1+X88wq6uw1IsBAv9L4KTrxXq6LDB4RAK7vXlo1ljTTrUsGQ/tx7O'
    'XvGBSys5wQVtzHPbTnC6oflwxLoypuwMDlQl80AMwCLiygh8ASiSqb1pqAgfeqR8gtVo0PLO6vGrR/TbDO2GYQ3PUt10GHv3jmlxKWFGV5ZyypsKO1q1QN4c'
    'D2YQ5pcMJHPjnJju9T6um8u8c3VbfrTc9iVe76gOB2B/jyevxPX++7ClmkuhkKTl3hGvpyOq6Xia9SYsouKCv6DxCNb6er/116z0xfxBNUNWGZHG2ukfkLqQ'
    '4GVYuUfTZfYC4b+dkTGbiIvoKt5F2G7ViF5d9MG1Wc/RLNuqer30ZKrp0NrDbOhF4WO1bk6xIz639R53hFkn3Wz3hKOXbc7AFYCL2m8kDRy6klbjsDVdBskO'
    'uM9SC3vQdJ7Cyt2fJZWCHCPoUEOZZ4FfsJb+s7SsZhwQBE0QjcKSHZU+Fpg1LZcXdymxRz39gKbVUpMaGCtp5/zdG4Nwj0wOWuh5L3IeXLZ07KovxdWAVOVT'
    'zArBgUHt2A2Dr/Wrvvei+Es54zgii5tItxUoJa5dH82mKv/8yxsbt6c3WRX83aHPATG1HOPdlDy4up51pFDnlUV8KzL80Lcit6B1KywVCdkeA55Ur8O60J2J'
    'zd8OdzjYKljJTmARrAhMrbMB4llgiF74prU9/PAh/0rcY8Lyt26Mnf3SJlfd0G7Hd/OsDRPYkTGyjJn+kasHclgONQYG8ocZhRhxO6o9i+HJGc63TpkF51oT'
    'JlcGJfBYPJEqFMUsUMBDrQt37vw3envYEY/h+cBSVvDoqZZmf104lksrjh2n3X8yQqen09I3hJN1QqhfXikFN3eQiK6Xc4QgxVFjUO9zZbb7UpB9RPn4nGYU'
    'llLYXOfh7icX04cPwfjycBie5sOdaTw5uwWM68hk5PiYYz13vMVxam7TUuNfO9TuD/UswZNxNlffHpFe1JQGdd9xknDtS+jKnC5YHzq15b+335lIOIPjG0Ui'
    'C43w2pJJ0Hq59CxRaaSF1qR6UWNAUdACc3IOlJaCQc6WTX/UKKdq9R7h+clJsnjBaExAn2ye5RTTeKJQtRrazzMigTUEcSk8KuQkF6veOCOAeZT4wk5q4ExC'
    'v2Q4gOdC5fMGUlmfJAeExSxdDOdA1pEqR8PNFPHYZwdKGybZzqekuzXcKus68peFMzJ0tiV/AjeiMLjebxtf068W3D11sV9Znv+4wAEWP12hYnMZ0ThmTHxm'
    'NzBLCWMmpVX5yS0bpQvAuDwbTZPgaR3cOoxiDp0jygjjcEb/ZL2K8ACMlX0eEjkYODtOhAPVSanA79zRgkrcBcN3ctA881ed/WImFP0Afluage5kHj4PaCoC'
    'YVXr4mo5OPuEHUYHWTSLpcah/5KZwsynwZozKzBGa2H4E+LUR28vki4RRkSuoxXzvVUgvszxlx0ubVq/TJOfCCAcrkU156yRjfrBlrkj/TBr0Tf0+ZwY04LW'
    'TMuAZJ9bKte60CY+4J7jwUyuTgAJCT5MbTn6kIpuXZipMg6mPy7O4azMsQIVuHWsh8kU4DBQouWqqHzDBpyzbTuaO1xh6wZbBnLd2gJtFH2zZDPfO1u0YTEi'
    'UK/YtrjUUZ8jlO6xRWQL1X6ThJ2fuNRceUBg7/8AUgZUn/t6+99VUuXZMyU406g/BkMjr6Mc4LZRtrjrAFBnC6fOUSumWc8w+VwJxo7rUddJ3UC+eMepL/XP'
    'g163+LOs7qrGPJpx+IM96+W4IAhw+A7AI/zatdIpRRWhaXKFMPUHYbQhbDAYh+o3MYBMzEQUbNEXD6Loy37NHZnYZcvAggn69AFn/uUnELZr/zdYMLEKmoBc'
    'zIXnjLM34hOMndgr0RVORbmSZ3438/LGfLTDzVOv72Cmi0H6yMTR1jO4LBqvO782yiWh0xJ6qBqFAgfhssGIClRr1ekmPforjT+Tr03m/rPylVxhTvtyeSny'
    'jsy2lhvev+K0l52WyxSnGeQuRBX75WQ1GRWHgPgsol6BLnsYY7my+FqBI0OjqcMW37924E6/wGGqNHqH81u/6UF+cj41zA0I+6TrgL2Dx+vEyRekBPw1nihf'
    'CgXU5c1+9no86n1nkToN6q6f2oEmGoNlstKDLht8iaB3c4SekhiNNzElTJft5VtvqdZpUonysCVmv4sz+9S4dx3zUkLe+mtFFcIWi4GaFSYrcVjM9VWd1zCX'
    'adgQXbi5FdxjBPgY5ho0TycS3TEV5am+S1vO1skFMeme43tB3RgomBnFW05szMF6CDiPlgOyEdCm6BYZRpt+P+9iNKcmKAjMQTUwpVOjQ0OFfKsgs1sS0aTL'
    '3njZr4ic3ybU/aIyMoOZyFj1bhdTKAT2xka7ibslRduvCBDVXIZV53JANtZH4JSVOMfxg53xovzjbaS3CGmOpRJKuZb/miNeBQpWe0demwBklVp1YnV9RcTh'
    'shCRytlEpxSQlIVHY4VB/CMW5N13erh52wvVM/nsBMi61L715LJazzefY/LOlLP2qS8526DNaCYb2c/3yDIzEqAO+XAffMrcGJL0X6Q40QfqVqT53K9spoW/'
    'vENU8xjNV77a/3xiY0Sp9PVq6NgrI4PseUe+3hiZxFYadGugMAY3l0YcyC3Nn3urA+0h4fYqqqOCjec4pHrWc716y58eRE9Qb+Lz+IIz1XjsuvDvVUt6emlB'
    'AvYIhznvqMuV26P+luaeLY7z4+9rkAN+qede7BiO6T/WcGuQttlqpZF+GK6DDX6BNMKQI5pkMix+EBc2uWxG2hfvJahIZ0Ggk1tFelTLDSNhipvYUXPL9gEO'
    'KE84ApA4+dWgbv/0sdn6u0bq4KNPaNyyBhJHaMmNW893dz81Iemf14qbgQENHaU4VCKwinMGJHjCopB92FMGfwZDqxxviNZ5JIRiLA4DGMG3ecnCuBTDIB8n'
    'J33mMJ1l6RXoT2qRwKcPgVvB65nUU9w+hgmdGb6RTFouvEiKf3akxwijIIVGZUTl+u739YXEPxiwHf/AbJPCboPZW4SeIOIZx9nu4lGH5B9COJBdzcWQQzky'
    'FnEgUn1aoaKKTasV9/s8ibTvhuv6k2bbUpLUnvhyWG8VJuOKhTaStghXzsPjHc+imSxgI4Yom/ws2IHeJKOtXlKw1R4dU2TBQM1E9crgRu35mw/2d7cJfF34'
    'Za26VwbeAwKwK4VTmju+qBZHV44NbCphDE+lXcOPoUDVujtGlvtb0R9S85bJt6pWB8o6SSDEg9nRUvnoffIcYtFSIiVqKVDtj5hdJQq1BR3Htbb1ns43fn5V'
    '8AdCEnU44Yocc2vbXaBDKokWhnGLPw9TCWGMCynwYXKvu6/pBn1QS4r6eWRdFR+O6gTkuJ2ny0NbnMSnBc4wKnYUZv/otrh0yaCauaweLSJ2XpbPj5kMls3z'
    'BNmjf+NPsfAaG7txvnUkIQiEe4Rgwz4u8DUe0CuNcCZ+5xUBWuTG1g8OuEkBOmWhNW3LaBLEuPBMbHMwePzYHiQPu++N6uWyVYs4wnBHvupViAYtAK5cXe6a'
    'y4I6sKLA1vYbOq3AOUbLNw2wpG08sI0XOdCxKVt5EZYuCFdsCK+B6oDS2A5iIUCQPH3GlxQXTAGFzkrZR7rXkeOpy+lkOgBMg2lZ45OTlNx3pMS6lk1lYfup'
    'wZrY8Mg6rHUTNVqObORho5ZG+G7S+Ex7T/rmMCeqPb0v1i5KmLXuh5V2aBZsDOqC4LWioCouBVaBNPK1UBqdrQY9YElTaNLJ6eQNDz4y9BBSom0o8wzdX2fM'
    'f863eJmlsLoyONU+g5SlGChyF9qBBjEshHpVXaGs1WUhXnbRKLEMDELpnLoFns+Qz+wp+M3f9ypQ2BbSkUBO7/7J1i6qStMNzoN8+8prM1Afr6CNxmKLB3+m'
    'NwwNKIT6m95dyHqxOVYxnayOzr5rTiZFsB5QPkee0DnlZkqezoPdVKuka/qKTj8ldzP0IJl/YFBefaLFWoJt0pLxhcC7EquVsLXZXubc8CM4TBR2eBfqs6Qj'
    'fV4N1IGVEEr/2WenQY0FnSNX2OBdTm0FlV5B/7HUJeIv82lUSYvzfzz9g/v2vEdAd2Y/SWnId8VDxdVYqItABmbsz/ABvYk7HZiMLHktgmh5lRO+gsa2jSI1'
    'YG+9porx0wTvE+ejEdlIGFo/9J3EJMAEtYfN/2ftXsaU3NE50E5lRnWJuhY/qM+LgCTcfCPi7QawX1F2GwC0DJhRXlKnFqHEftFY9ilf0KSUTZyBKohlhz5H'
    'MGfim5ZmYYjeR13XimQP6lmuKyZwZJ3gQw0f/8U3PL/21IvYeQfrtVdZjqcKfZ805amiFDQm4ipHP6uM41K7GLoAnE2Mod0SV3pPnLHe52qZcGpvWvCsStd9'
    'znffb39tCkJ4lqUc+0zT7bYblG6y5Ax3DvUEkyjLsayn7prCRoyTKdq6hrFlGl12MxuaVGN6k45kCgfgtYOsGi1ZGPcQoTqALU8CYh9k29CU33/wylZcIIrj'
    'QddzlVX9Otx3zDjVfthXoLJ+Qwn6SJ0GsfctJNx8zUbaBCjFRb0WsInbp0uCYNQ0OwbJh6nh8Bqe7sLg7o/1Rh4ApckNpcBOyqpQt8J50DbaTsvE1fXcCBCO'
    's3cbsCo2MNM4SwvJVXMKT/tVQ4qLmkOMl6fL2sQn0FewCeWdeI4Cf+VG2PyIVogJqkjAF3OZ5kUJ5gmG10wlQmmUgSTBr7Dmi6OEIn3+h+dvB2mFARX8aMBj'
    'K6+Kzjd/lch9QaROWEu+L9Nlrq8Doahs98mBz07+iOmrwBZB2cYBpMMaLbtvTeI/dm7aTZ57dsbWc2rAVEGxLnLom76eucQf52s8Lnj/w5hRKy3P+avFFFHP'
    'JN9YVEoVazx0VxsxlGSljJLe3QKFSKKwYczs2hlzmwl99bhy9nbZ/mW+UsrIoJM3sp2wiFW7nFWLV5VW2E/XpRBZtHp6KmBMkFkv68C+GNVcwygQfvt1yYZo'
    'S2xDtVksWqqDPd4wN192jrzb+Y6NT6ZIS7PNHVHPd4qCJUjjAilohKKr7NbFmxYHWCDafDNrZH74mUb37ySi+jWypF7cxRCV0wV5W0f7g7P69RjHL9QvGV8a'
    'ItlBDwt1/fdZwsgXB4b/4CEw96k0C8+3xxO0dNUvna8Eo7M1BBbx27uaVEyhUZn4tzd/XrZFvgQvGWTpOgI511Ss+/dKWYBcnyCllZoSNBRktUpSi90xb/qf'
    'MC6CyuR9BsWzA6BlCAAep3TT+UaeAAc5nO79Q3+cOP3womL8T2Vdcth/Ma4XsOYIpqi7Aved+iHpq3+rQZPIIkjE05T0p7+xRcaSPnd1TRxlECrJV6Sh3sAN'
    '7O5w8i053ZFVvpj/5Z/k2gpJS8h6yx4ujkd8dIfjqaDEjIUdTl5mzTptpCutJMebNMXG7hLYw+zRoWMTq91eck+aWnkVDsnHjP56GMcp/lx72OL31jsMWHr4'
    'dus0a++okYShG1HA8dYZ8dIV1dDrpHdTbVgo9bzpj5Ww4bLMry7nrbOxRsNkogzdfFnbGsPJk8R+H6GQtks5T4igCmt3Tf/cg6rJBYSMf51w4cwDr+l23+A1'
    '7SKKg/LN0Scsw5u3jFfl6EVBA0HVJn3ro4UGHKDZ0rrnmNQrbKAnwrR1almqreHyXzb9mVG17tLC0OfPz6Q623xf5mAyw7RqEvDjcG/dRFhTRH7AFRsNt/K/'
    'KxmRczEI8vam5fF2CBev2wRKoOxv93udo3kpFfUPHEZwRCitGaujsdWBqC9FsTXJC5gTp/yfJPiN662oraVoHBmZ4WOiPEKXhjgE1o+8G4Jul4pGmKXmf42+'
    'zR2Ev8TbONSijpyYaDaEaJnrmjZ6D9J+CAGFO/7gz1ibnXGIJb4wEQn1VYeC8PYNXaTKOKt6giVQsV07An3aELClDG3t8l65dl2hjZKlWbnzeVEs8he7JSkg'
    'ueW2bLAOjvGFxSlrnpk+4ansY2poYx7r+Sf1AWmvBM55R/ksDJtK/JLvF/0EhI49k9swZoDd8IDX0YADMcG7wCk0ueSuq1FKUh5ZHiInOTv28Zvyit/b+p9P'
    '/2qQA+NuMorTgvlcESkOQPbpv+GecZb6pSi5LIaFZA7e428hV5acNu4fy+1/5kY2kcJW77F1lYX9nSnN/Q6hSHMHHEEgk4iQXsGBqw77qkLz2X6Yg9rGSmJv'
    '9HWstZqZ6kdNO51PwC331YtkAwD9aSRx6Wa1q/qxq143ICnLxKdxcnR+q7wuEoM22ldvP0UOj23ssEeIBm9B5vjethqj2eKkYsYj9VQFLDZ2ElSyKflN4iW7'
    'VeEuGQ9LHnc77CkkrDaBlB8YwYbARU29W7aFsy6GtK+AEbilXQ5juSTb8mYSo9LxRmtopmMehomzVPWX3tUyztd16VRVUw4LZN9JzDNosy2o9HC+7wo4HTwB'
    'WNk5ZkeJDytL7ZlSH8AxuYzcpIwRlAlOoxGRQZx4hkmTXomTL2C+3o0g+WrXMLukBcPK45ZLiE7WdRcmETLGGXChOIHObfBoHi6EoZ0XqGYVVuU9x1cwVaSj'
    '233SFbOp6vw4cMleu4YJZIcG4ZVPravsGBoxLvv7nwV/wD+QC9SXknwDC2dtG5wfji4us7hqrkvkETLKAfxfneN4ZuUOI2NNS06u8BE4EktL5YspwnoTYocv'
    'GPG9l3yJJO2ywX0tFPjy6iXEOyMFIlawVXM1W/dny+wgh4YwXJ5A2DgjbokFAPhjhUYt6XOGOhOh0QnBOlEg4/bPphqBHQfS29MVQdJcz5mnhEJ6d4zKRwr+'
    'BBOWwQd/PMlwkfDtnkDl9TfA4ML8IB8NYCw5ICujOSICwimtngLxx7MqLbhuUW38EvuWsJSk1WF7H57UDnydasWVSSBAQXp12OYRJ5ctkTsWm4kAtJTZeiZr'
    'T7EXB30HlFNiwhxehJV8BK4v1JxqhRDfrX0Tn0zonpTrDTfJQMzd/0O8UFnlpQIdwZMw2t25f7I2V+1mtiB7FBXXNlagMYkE3KGQb2Wb5ZYbecx8xey3kCTb'
    'Ok3Hhou3hCFSd3xldahAeE9O+Ma7R+F3LRJzbtd9D6/weYaTlVL81lGmO+ycn2M6zLIzTo6Fhz7p1HuMMvZF8V0lcz0SujHoNdJIvJG/8mkjP5xWkeIAraD8'
    'WBXIfzczusWEBQ9vUKxTZk1A2OIOuMDM5Bo1YCpdf1CLtO3uBpmqowzlhBR4/RNkDkdFvFZDMqOQeuds+M92kVT/R+ayAVBSTgRd8SxDJJnpJ9v9C1Sd5TVE'
    'ehLwhr6Hogpf4lrxLC6EwGd6lZ8g6mZFMCrDt5xRTZ41lMClFNjuYtC0pgGfZuOi58Sx8yT5zLtoL5flc9MYHLUzK6qFtvh8r1+H1Yf68PwC7EQVlZwZ/hih'
    'jJK0zU6rIxAbiE4Z0l/4xilVHPSzzeis6s9txm4ljNA4onpB1u3o5plVsfAUGrdLCS9KXbSGrbe1phVe3yMaC9d3a1FyMkaQJmkKx0UTIZnoZE0DQ4ALi2Ah'
    'cDsCDlmcoG09k3Pii2XCPsrQozmoTVMweGbvNFdnEIdbKce+gXGvsv9bOR1Xs/OnpkdSUkGQ3fmtT7XAEMFmiKkhINWqR73ppPTHe+qN9nZxjbb9zeDpPBWH'
    '3adb4t4AxbQ9HdT5WwXyizCKmkZVGsBOG+RyEdjhocwOlu0rMO7+zP912j4tWehidCIjJvjxckBWL4D3XnlGklNwj5Y0rVwH5n5iG4xrSyY9ziN0I0E6rhJt'
    'wGiTVeEKNrQ8Fg5yC85Sio0Zcoj7hhWOgX4fdPJaMaG1KPCAIFX0cY7qG8944kDNZZZNLQSJe7+lg0l81ArhpcUh3vMFMYebWmvolYUGpMxi37pP4Y9hgUPn'
    'hHmTDEL9s1VGh+5D/NHq6D9mcNZF+VQ66M/Qyz2E/MW/WJammgRClNsROS2/G4OYfEEt9RfX5lapjC8xL9zfcxymFSWDCqSTIOJZ9ffDHsXKuw5sqaTeS4ng'
    'C60f6NhMAvFnvppjPd4wBHD+2QC+NQcPGYhDcqHEpTBAXz/ll8wcj2E1UUR2aNideihALplLd/jHoeKXRXf81S1ychVM9sPZTp1AJtmJBokPPjnsOCv7bdO/'
    'lODY2EuVE3MMFFtiHsL83Ah1DoNTFxTihbK7auIRpzvtxrJJBLsGhLfs8vGnTxDP1RGpPL4Pj9MtGqsINVIpZcfIQuv6d2Xf2imWTyT8twk21cCyMqjrmqM/'
    '7mWPJvwTQ1TDzg12HKyajsXC0S7fiOZ/+3h3DxN0eAZf+FQqZRmr4FzRBu6kOrih/Bol8U+KSMlGvGdxhxh5BlwUM/Szup5y4u2mpXN2yxLgmMnjHU4vG8bK'
    'ZJZoxeYJLt70RHt7rEHGd5A/5yam15z3upQqgU/MVHr6ocRejL9hS6Okj0my9sIzZ3mFjOCUMTqgtaUTw5PVTAdBguhvwBa4CmybkCDDj1r9zlInrQRgpfmk'
    'aDtwV2WIjTv8Cqy9+IAq83+RR1X9UKseigAc1tb7oV/iZ52siJY6mcxEQ0dVNKRzrtJFbkXNJQZU9n8eyL1dfeCTx3FXnfw9zMqURcoZUPlxPsXFLhCoaNf9'
    'xsqqpzOK1nOGQ2UZyZPSbpcsfvC+5gukMC6GEp0UBMB5Oupwbh9y5B5TaQU5vE0NX3LaWILUp86VosX62/+PjePWAFz6jlIcMbhAfor2yf2/jblzlKlt3FzZ'
    'oUUiWLAVOtIn0RvgdeTpIk2YF2nb1gOczmY+7R8MsrRYFe1QY2zJwoQVH7nsfBgo9E7qrl+Z293qscHQdR9Csm/9j3F8gsiIe3WLiqe7TSScJLaeMl8QweWK'
    'oyrrwAxtqwIDz9Z4XF6KNbx5TstrMvwidFvnoPwX50MKYLuxHyp+iNEOy8Q3Y9m5ZQ2jsP96MluwrGI8O/3Gp3XKI9Am81Qxnd9sfVfdl59BfGXlNdLqvW3J'
    'xzRnWYCHBeFawVffj2xLS5AA3swnh1SEsEMRE4kbxCEiKINgq21OFUAhpHdSfhdUvrWuWzX8BFcbdK2TdTrTiCBdbaLCGsXQOKGUFt5XVsXtv1IaxMW1yEMH'
    'dFArAtPe1m2Gd243bRZTKvh1MOZK4/GYQFdKBKB1wuGZSl0e9BzONnM9q1nY0Edf8O3ULSNQXRTwNv6FVsZRHlRnHW5E/soeZYpRhu5r7SgDe/FynpNmyjUL'
    '5vqF8ybfQ9eCLHrO2bwT0t8P3Y9ygsPxJZpuPzEAtimEpu42nIbUdBkKuI5QnWUsyWG5fBDcEjzIvCAaw2mjTA8nsuhfHnXhgf0LDuhn8tF2JSEd9vPcVvme'
    'R/DQiRN6RaR+Tmujzsn/eHJF8o8LJUMzpdeXJa1gM/AjuHowAu74oZqPLt75T/QRtZYrPEs1yYTeAEikxqp+hzbWrybG0Ox6cbKgDERxK/sKITYFTKuUroo/'
    '+CXl+eVqChoV+9/ecXoFC6of+YGQI3zYyGImIFyONX+l0AZ7YNUP/cbnQKry2ObSaBYf5j5KdPOPXl+6soiRXNQPcULuVqsAWVwCO9RSUCTSh0uR6yOUpPru'
    'EgS+Wa4i82dx9llC9eeLD4dbl9VUcXuavbXnb3D2E1XtsyQ6gbWsakRA9E3jSQsvJfIgUuCPgHN94bqrcJV5WJ3qOyyIA4tc59fzKvM3kFURim+x6U4zAqIR'
    'x/4BJAAdu1DFyYLQ6w+sbDeUSyiBa7oBn/2DSyg7oq9rUG0Qc5dlwiUuZZ+HRLJeDWWajmqjG+G7vzhzN0oLBpk0rxJ5uQn0LGk8KXeokbyo5AiFp3LrepWF'
    'YjMND7PH9DBOIln9LrjsSYQT4jyRR7igIsLd8Jg0gpNuq9lnVSYJjbPlqWyauzW06rib7sJ8TzBsWVue6jhcFY3EV4j3Wle632QRgWdN7gYT9Z0uLHx3qtEY'
    'hQ6Xk1MvMo0P+ITkrdUYOheW0oD0j8LavVzBBArtHSsOBC9pe0N8UulKf47Qro4XX014ZZrknHcE8c0IDtSfL3ZNnpHqjnOAHIMQOsZqkWNz9lhN/5pYmLVq'
    'wFV4Y3MgcYJ5vFbp6uHkTrBAk2gOwVbIBx51Rg9zAMRoj4bMlFoYhrCoiyQRWWfYdrbhqANB9o3JpsKLlYK1sC4+869I5fveFiFJ0rpYa+2I1qCfO0cXn3is'
    'KQd9f0pkEEqdb/0UonotLX+gRlWgHuXZxc/De1d1lFKrmDMSWj0Iyh4uTY2zzFJETUkC1g49BlWCKcUGzMkegZrnl40bzK/MSk8jM+Kz1TlMfk4tYX8Zs7WN'
    'X4osWAVsNX5fAhoywBTTN3f2dApbz/xFMdylFcEawLXqqMh7FUjMZX8HbVST0TJfAwhWEtf6Ztd0+3ZI3DJI8dEhQ3IPT60j3qAkKGVLrRUkFhWk3HEg9QL/'
    'phpgQA23+JhTI5RVHmYvjtEGHmimS2yImNLZkoZS8i/ZTjL6Tw+Qve1MdbxyrVbk7YTvPKk86Y2Y2aiC6HmNp7F1k8Ht4EGjnVoC2q1hHc4wzONVgp5PvDXN'
    'CjLCUHuh/RDRfZT3ZiYNYEfwaLL0Rxd9f/DANQh2w0ob3HcL9iuDKTbmiKeG8j+U0D6YogDhfq3eYlquN/q0UvFC+IY32JQ2nGVMBvfQdrHNIoEeE4Wh0b0K'
    'taPgL4lsvvUp/7xuoWrlcbbgtNrg6tmWb40781+2UEVn3EVfCdtqWdKElcm95f5CaRV7zCla80DCd3pPLSWlpx9NsTx12fOQiCdEDatlNhWUM1dktGf8zXPk'
    '+teB9BAwKOJROGt6RxtkdeBVcvpOF9Ijs+f6J0oFYf0850ICRxuGgMyRM6kMKqfhT9oEWfKM8UAFm/hFpSsX9RejwUHbbSKSx3yE2502/AtzYQkHqkzvTbJo'
    'AXiLz2afgzKGjpLrZTQlcC32bP4Wq3WyNleJc1dg3lojncaHizja2iKxglKJ4nc/BrH3v5ONvMvJbm3pajb8teWuS0EdFxY0aE4dayzljv5BMVrar8ZsDiLh'
    'szzgvxtSk1DXV+uuwLcddQllQNSmnbiITvJ6dnKsCa+8HVqZ3Lxbh8wBrMC0RBrDAkqlQgpClOyWVvY8ATXB8ziyhFxbcZyQe8zWGAkCBU6/TFr+TKelkh9v'
    'mY/S+Lw1UmoR54d3eyJkaTerI2b6jD6xoqxlBFKxGTztkjXn39iu4BfMNFYCYy83sZypYZPy3vKGLQ3BBRkSOmG9Hgmhf7d/+/01UwnRvEUDtsk8sish6o3I'
    'chFjeMlEqtUYLLzYOOnvKb2uvGFmPtTmCKjc6m0QO1CFFYarVeJSMR6oyOd6QG5YIABKweyYxp0uUtwKH55NVUldU/6CX2RTaU0TPDfYj3OZOIpbWH6xdvHQ'
    '27XRMIerX1mfkSmQ4DOq5enHAg+6Pw158A7ceJOTYp9J6Y7ij/X0VH8lJz4PQs8UBuOKVIh8/QexbPneUu7gKICjdlYzZkXP3bxiyEXeA/HCLIdU1hOzhnLP'
    'cRHF5KJRmTehdjVf0xVXSzVjmJxou/nuNYYjNpKgth9W6gspwwllpoYJRBHg8w6Ma9TM4/IHEfaHGa49XfWn8PufJj03M6pdC22nmMqUC5vn7VHzDiCDv54R'
    'HWSOJSD2u4472furrfWcOrNH+6BTOdNRK1/a6fuq4KuY6yqLOoxmh4HIk8yusDrjjUg0VhGGK3iqFYMh4+GL1rL+YkMmsBYApdtBpvN70GCThsXomRRbN95Y'
    'b26cUJUkFgDGsRYwgCP2F1MJA1B6GgUlyUL1yo2oTE00NdVa+x1y1lxG3aKFDfnompIM0RJ5liSCRkyBseWbgqEnspfEEPR75BSY12Cb94h7XHICojPBirjF'
    'UzPKCG7+gQf+9F0YexYT3C6SV0EgAR7v/Wz7vnBIbm6CY4Pl9AwurBnn4Tc9rf8fe4t1LbviKdxhNSZkRW1dj4MEjoFjVIfl/r62XUYVFBVmiIDkwuYRB25G'
    'Hqu/sRMNTTdO8u24oyKqDwV+GfWO0+ToEjcXfNGBYV7Cy5en/V+ZTmQyYxbuynF1eOaK+QoGhYx7QIOTXt/H17Ug0UenAPFhwGWKf+V/sLctYqHDx5V3TEhS'
    '3+WoVo8nj7fxyiq+m3aU3c5KU98T/A/nxWV3K7fC1EqJ0dODEs1GNeppnshQMrQCKopzzNfd20+7QzecSb9p7bnc4ypbaibMkjvxqVbxlaWKNIWFXYRrRfKg'
    'sa7DD0Fu78X3Te691TcL73VK8V3Gjp+Jy5MWP59Ws9YLkdLmnrvpmkrsm5jaOtSSHTC42fl0oHmawshFktq00NuzL43+9AXgKrPZn2MPan8WdrK2Pk4cNA3A'
    'n1ZkW5u+rdrQ6+gVmjssyYDwGJCAOKYKV00CLqG2k0eIsCrp3+k5ByAc4BI81JNsx/kA0QRZd9JTLdthgbTsw1Xt+xbxuoHLp4eKFFmciaBOVvRPPcM/TCnv'
    'VA2DVpVxs+mUaExaKxWLSMl6/IyH7iFRJf2KJTIrnpf+oydiVBKhyqLGLc2Spwtj6kpDItfAWQBFq0NHsrQEgQl/p9Qt+psR+oM3jx1nT1QVOefoWZZc7UFE'
    '86xyQ1ZepPO8Mo99BTFDv+tHJsboAmjcMnueMDi9NKTV0/RnrXeNqJVli9czju0cGfW9fHZqPzv0Excnfu9/RtQ6G/gBXKACmoiJuaJySnsprDh8ykc+fN/8'
    'ERxO9wFkxZaAv56YEXIia+0jGE5viEFytkvlvojV/ogSTtzI69y/GtVG37rQLQPDGrPUrt5dSLhmc2PI6+imAqRnAGGv0+jzu47HQND6PKv4KIDxTAWUvAKZ'
    'YTbKpI4Hr0eB6L6INCiWEviyNwpyclehMToyyolzasOXJzWDVxUcUlMUfq+cEfqpree9cy340PChGfcCSgi5Qrw+ba9dWJ+Uy3wyf5DrFvT5CvwUa3RSBzJW'
    'rSPclxi2CkUq16MLNN2zubw5kWnxatGHXdAAlo/8mocWDH/x67eUVeYfiES8AAFLbQqk8nT6KuGjDw6ly6eZsu+sgJWFQ5r7wXQCcPUThOoHjtww13IiP5Op'
    'LMZaldLplJR49wsjM0GB2IlzXWu43svhs9UzG5awmbJyJRbeoROm69uCUDwPRCdgIHAhvCc5JHBpTNvi05HGNayHTWRly0NQXveAGjxXHMhSXOTSLBtv5Gh7'
    'tB/51/hEHiB+x5TKM3js1yv2DdQ4XTmAEz/z7NGdZfAh2Hzmuo0BZ8iTXq7O08YnBUkVa0wMOAZLBpP4PlbfTPNMSFDyCjdiaGv/mE6VW0ELMahpoA9WC7H8'
    'setgFP3FDpoQpfoBo61k5EV+JNLWF2cr7N/eXk8lE1/4gjbCfY0BfpyGdwe6MYcKsCnhz4Myi7eX7j8EuAQNEG/oseb2DnVCOCTyh8LZY19dCJevsSXJOpC1'
    'F82QfWZH7ie0chh1EASQ7MXeUQIpGTpWT7XmKAgJ4UhmB00sWfTnbxic/jnxmtGwKMGbEgp7tq3rx6BHZk8SSvwnDMgxYnLYK8c6whAa47HMGLvLY4LYZGpq'
    'hRCVAx4xNll/xhKJcwJpbjeOryhvGuVOK1rJI1O3jCpHac0Vha6sq6JCVud3Q8hUt6qVRI9VJqF90/3o6FM51+XxyRlywZyuQqwcxdZfyLIDRAp8GuAtUExc'
    'eQV4+HqE8mv+BqUn9HhaUVCuMZVYhkIZAyI1nXlVVLusuE41O9vrh4eeUTukmCUbfr1r14GW14sN12YQQjNFqGk97Oyo2zpVqgeX60Ktz8a8HkK6QK3yB7Sp'
    '2d7ed3q4TX4Jyz1mNPQyMy7JFPldyrL0HusSnqXVHOPaTIvSPKgTMy1hOgTBgnnVNsIr7IdAJrfMCxR/9finMtoA6TJvX3X+TinqudpyQ5/nqZcLAxIl9nma'
    'B8dqItXkJ6nAqkZZBVnQUxc3YRhNXa4p/AjxXsQ0rgds4IXeC7KYEAE56b6PmEH+7g6dZ06sAuRHGx3pshNFlfizmoHpKUegsEZTU/jFLVPYeI352tddR7Eq'
    '7hMYq7HYQ3RzaE4UmEnpCoCUIBUUCAoT8FBd5Ezz/p3e7e8A4Jfq3aBb/2D2OSBgR1mTlbmdq1TvMhGknQf2yY2EVW69b2KsyeuH5KP79jI8ny+ShzFg+jUB'
    'cB7b2y9dmABOv4gfmJQoERDnHkD5MPs6eNnDXYjuwhKSHKZLrZYmyhmMFQKdHr/DFtrdkWLyF4pJDkTfbrZ8scW7oljvx4e8FJ/TtpQmMC6nh9SdOidfyZVK'
    '6gH/t9dBcU6Jw2LS/b/xLMyfNTi87+shBVDZVns/+Y1o5jJcSzxg+/WIN3EH81/aHsddWlSD+J0lI1XnCpE9Arij3IHFJtHhzt4eFq57+CDOppax6fH+cesr'
    'cxTp5Rc3HMBUxBfAt5J/43/g1kzpdCOzbFMViV/tnE7ka+QSEiA4ps2RRlHkdI5cahV46HQ4qBb42/nZzWdbiiEiIJxM8EGeYUsMUT83KNYQvmGVv2angH2D'
    '7yDdxPbejVoekqyn2zsjs017LJUSgXAqsAuwhUK+gthT3z5iVzwZIPlWmtnVNzoZJZ38twekEV7hfvvpF3ehQ+vBl8SKMKPj3j6ugDAdDWeS+ZsfZSyiQ5PG'
    'AXlsLLWpIIvk/R85zzTZBtYY0d+SyGq+XdJnca78vK+mvoEsGrC1H+Vxp6keiDhEYDGHorncOKgPnH+fo9+u34Lp+lCfs9lUN+t7/ez95A8iCvX8UoBoRw32'
    'CiL/WW8zuMOhB3vOfZc7Hfc3sw5Cas7H4Stohd2SI2L8fDUf9dnAiPBbyzF1DBU70euVSg1sW/XjyI2iJpLbiTvjjtxG03mCCgxurlO3RLFZY30rI/zoGiAE'
    'IRNeeG79uMmC2OWOJQLp6RDb46VM9uGYauDdPYFdQb/xlRHsCEJm+ebEW5GtB+Jde9RuFG6vkCFkRuMNgWwLJQCzqBo2Cq9maAIunJenveaBceeibOw51Qe7'
    'p8j84HGliN9EVSwgpmVkpbeCNG88PstUhw/or4ntvsywjgyzqvn1AT578hgAFb4bjsDff/0I4sg65hKdXLcgY2pyves+E7wZ+GGHIOUUJMLV3Y0SGgtm8JW8'
    '7/pk8kwzLNxGUEsOkrfplhVGq17Ya9sRpkT6b5P//YGc6fiKpZvLG4zjCnjUeJUr8x0Vrv5TN4DrFb63BkDerIbodhpB8kzE4rj8i4CRTv46YiPnGD4/NmXC'
    'JNAr06jiu0dJbPojfkKpsESGjO6ZMjZ1OifTIs2weXja1kwCUjKrAAASH+vDNQgvbDdxT5h2XBNRXHqx/ELKj/ArbAXqwcEmjW2o/K97VQgpupSAeYG9ReAS'
    'oFxgaykVjRDRsipi561YZyOuZ08q/47QcoBu82dreiWJ2XAY8VkVBKfSjw6jWqWz1glGGrwgAhuayGxYpDFN1DKqKpqWYG9ndbb9B9M1Q/gQyo2aRMZ3cRQP'
    '5qD7Onu3A7aCQKt+7v8Aj2nMWwQCIKC1M3ZED/C2mkkyYcdOaiHCPAEPsdziO7aDs9jzc7ucEKYf7An0clZJw0E4DOJE2d16k/dx0JXaMvj7EXmnJj4mZa7Z'
    'LVg67fZaPewQISmLg8P0eQKNljkXO08abb2hATjGNTVhvj9axZdaRur4z7D8Z3uGBuh45mIRI025+GTrDc4MweDrkOyXic0eR0o3MpMdqm33pVQLUZvN2aMY'
    'qGKbB1nk/NztpIMV0v5t3zQAVfERqIkg04PYMnSLYhdxScDudKKI1feOelSN57ijQ+tr94BoqoKwAW0gLNTNzcdPC1YQ2KGRh/fwRm/3QK3k88JpTHWsMcft'
    'spD1zs8hPmK+Xj0/tD4lOwepNzdT3wQ/iWQqDyeqXaTSvlivg1kFi43LZuriNX314Cn/r0SssqiGhY9FcHZhpZ83lfOW/tuLET5Xygo0WO2I65vCqxUMzbLz'
    '36q9wwUeL4fj3UAr5M8k7nkNi+vWJLDkKlr728tuP9Qt8zNOkAJd+MzcfoYnRJFHRczx6rPnNwmheJYC3skHRrwC3eW7LFYnkqJf9Cg+6BWIN5VSkkRWP7bl'
    'kyDLbioVEqAGXfR+93NRc3Vx1qWO8BJviIsLuSwMwyPzEpjkwtwrtZ9s0FK210+237iG44Mg7rBisdvZBtJC2uUvJ+aLVuDVop1iU03rsJYDi/KXhGFmdLZO'
    'ZWg+qEfQpuhD9WKJ8xUE4eqHiLGB4ERll92OqwTzkam9pCZu85KifTSwoz6eCZHsDgeQySbftwcU1La9VKIyxCthecOM0XRda8uCUKYudFjFnkUBGy2YnqPL'
    '4sDLZG75lcX+BvpEYrNVQOAqpoohC4dS9YUIoxCM9c1tTmms7VNf48vnF90pYDkJbm0XWkVYoX7rsackw04XDGSxEWMNzuAmjE8RVzZnFNIathnuElgKsGAt'
    'Z5OXf6bAJzDRlJnonrb1x0ADElLaTkyEDMNWN5Dw95QCXGl2n3Fd7AXkUcf+Hm5DzEf8TBVE75IzNBpUVPFwBSKoIWS/6n3fboz0YRA0aRVN+11WMxwhQwbS'
    'bhH+ehkDPSlCKv+bErvB+eYVURB7cHv7gb+xWAyeacb9vhJz/RXRs0/UZsjzyB/aBFHXTMJvQb9xLBL80EBpEq/GSVLiIKY2tr1T1l/zJfeY1SqwQ/ZHNhAs'
    '1WCDxAo+vamLIsynR7HLmtbAJsCPyoNMyWSb5nJr4wuz+jXAYp2/0ZBRr/20jsiVjGSYFIjNMq7EWX4OA6sDiikGGMBwQSAVFNWw80jJd2uqKwynh8kU9txI'
    '/mZjzMmEjggNW8nlsGleFbVPNeW3KwP6Jcf6hBNJijM+/5DP984ziTJeNsYnApWJjabj4XIDFnRyEoT0UOUUy5jvD4+xgE140aJ8zoHKC3L4F9zqA04H+pN0'
    'lM3TFvmUb/Fvl+3bE1XReZwpSFdRzbokbEe50IONkl2UNEt+8ynRL5XvVoIhoGT7tXuJalVTlHlEpg2TPa2RknkaOMxks9NndNpj67bQrtqBj96EAPIKw/NF'
    'u55MJBPQhCVC7UMRkoBPxxIe8nUDC/yTh8QeilgY+p37A6FON0n39E1Lu2gIEv1DSZJ6Q84B8aYbKIELxQRzHk+d+IRBOowLnCxMLxpg61Kd6TOEimShSaSI'
    'FkzYIR4DBz5yLr7YMGoBjYk6jFjm3xM5jscDgU50mCq79cHz07/QzzMo75UIeIeyYC5wl048kpE8AYzK9QRaXocsdLIy4xrPuFMYAvuRuv5bZZOKa3xX/sq0'
    'tWyvtvnfk6R+ZHby+VROSK1iUrVfl5k2GK9yZOMM8CuYx/4kPgft/DxAXiN0KUGRH9r3Pq0Zlm+CPTBN4AzN8TnqaApwKKS0yore6/ejVbJQB45GERTe0cO3'
    'xUNVguxhz3nkH/o4ZmEFw4G0d0s+00/gz1bv9Nz4FfontjDQF+hRGtuvt+1cZS2L9KrmZ5ICz2rzqX5DlP/r9a6uaGqOYosow4niFgDJY1ityMFMz7fbYdrk'
    'QpNaavPkxH/gD1/e8ixW3VRTah9ozTiIq99Mw6gT2vetnGCGN+vIpyGviP9gkSmzbQ7gQ+2j6fTcF/iIkaIYbitXpgIQ3f4YLokeQjdAjZDfuna5F1UwXQ57'
    '5HtDa293EX7oRZByj/j9rzMWV8f1urrnvwrkM5vzKHRgcUspVhfaOdnnilU1pNjn7PmxIiqNTLAf72wJGcjQGEet/0k5ja0PVbyZRWU3VOiRJeOnXN0+vkV1'
    'kEf90x3f6L/po+Od4M74gd8bXbrpf17U2oQBPjHLKnf+kqhJgioQUuu8/oWfJFFMbesGOKpjCQ8LlJVz+lKac4VBnhgc9hR8rNod4jT5RvBdsyMR2Z91JOUR'
    'dGeG+hp9gpPxUoEwwvcIR9criuuWwpzspDqm7yz7zZGVvpY8IeCfzqbwpRkUfDcEgDB8aeY+mzCpwWGoH4pXPHKTko/zmi4vV54ERIWIN9ekbUdLEofmXKpU'
    '/OfEwmGMk3iDd/s6Oo6dO52genxMQBqPktToHtMX7HJ5KTkSXAIP2DyxYFyFlZeYOeAObrGAzOqEcfMGrXlZIawWmEjxHWVaTg9QhBAQvk1ARjLzm4bcvJTa'
    'hR/kpBYqPvqwCCsHRZmspWTPDGkva99nbyoBOXaj605xPxB0mbvaetH4Ao5ZT+HnU/x0U/AlEMgMzaf3m7/ylsH4v++bjTNvPjF3vRhAEYegDZEYlLrPRo4v'
    'd0PdPaD4pFGL8/CH3XxMyvRJAxgdMrijkMKcNHV+XC6M1WBctf8i5g6mLR6E2J2xXvMtWq5jyzk0wmkpoQle2T1zS8B5Tphf1lAfVfxjPevAkjjjMzCvyian'
    '0IUyUBhFE0P8xtM8B4IpUj1QDmyUjuWfDxDctj6EAhdbrrX3hpFGRmLljTyyE68L2rszZ/iSFyCxifBizCXThmfBPvzdlBRaK26Ob1yl8z0xDjqW163FDg+a'
    'n3jNBCmZiPQgcdI/83CdgjaNgtfTWYNU8ChOq7OivgCvJeoqK8wTPlQvfv/0SZFJ9dR0GzY78QvcsGXnS3eHDW9Hzd2TKmHJGn9Y/V6XhG5S7gz+dCPHrcri'
    'qtsZPTkmZOZeD0P8TNnJinBgcueZ0oAHtndoeHIdSZWmfMR/0PZrwKhCzBi2vcL1tmMjq7rOmXOmGAhdbJbCL6Z1+eSuk4VMlXO8sTgVZIx2nqIbENzeWS0t'
    '8eG3dHQ0ZWXBJQd8GlVi6zJ2CwvYa0cj9K8nsN5Hry9n0zFUm4BDmSVdHZvCjkvuXUNJYnr7BeT9deJVk+L4V1Z7U9ndT62d95SRjF7bhBOlEAn/XKh3NVVt'
    'XuIOFKBhmHH7tcN9InSkhdFR+1CPwRcxn+ALctUjXJuDNmAm5GDz2ehH3JMauyHuq6px9eYCYJuV4Mip1mzJyMTn+/whmkwtkRh5ahc2L5euZylB/Kqtnvei'
    '+vtedr61mSSIDOBxrkqvjCslIMmXLToChdF9FJ9jdFU5ZXnghNQKLkD0zMZmb2N7/ooe8JJQ3AMxMUaJOvUBzvjjrXumiZA3j67qhBdTeU/+NoudCpn/stwD'
    'tKRcn+jVI/FZu8lfBkgf1ppqqoCTGwFgN9djj6rmWv3ECw2k+fITMtOMnnDvEtck2n2oF9qP+UxXSJAw9/6VohP8OUz2HyDp62qAEiTIIG1JDhPRkTZFwDXJ'
    'Uymmx0TLJd29hH00UPjT6us9DM6Hp9RgpeP9XvYcDTwBAUD8U4jtgQJHPUzYvCPUxslnesI1Hw5QsDiUYcrOYAuduzQ6ojyWSXE5MBpCaT2FGZhIyIQwdbyb'
    'Ys4iz+KI2JEMV0qbW9T7JsZ0HtJHDvrnR+PY7QFFEUG/LcYicoLe4ByB+HZ+oxqjXxvZonk6Re2JU4ncaoVBWGnnRl+27um7fmB1dNmkyvooFh19YssYoFLS'
    'RDNyLr3msRL6XWu69+AFlmsCk4qmM2vDg3M5FUtofvVsTCG9cffBsyX/HGl+RH7IVozbOYgsmY6aPxxx7qk+EUkGyIhfg3PKPbwgvmlDGNIGZuSIFG3RAtIj'
    'CqC8JkD4vRIHNFbqf+hd8Rn12ENgjAb1zBAl88OizpQkgs8w6awqmIWMv/2JJy6Lk1kl7qtsAljuiFyBr3iwnJyOtYOyA5dx0pP6jh1uKNcSgMR3ob/ZGyTp'
    'TVBK4PvjYFL6v5iVcvxYG/Y+q5LkPKBCBP83oUKEpgy7tmiKrqJ+WMifWle39POMdprxbHdb8AWTbQKQchYCG6jvdqgR8lLre2dPnqcXT18RpXLnuz5h+Xg0'
    '4W3W9zrZ6uDxEOfV4IqjXsXH/rHTrdpnDuAq6PRgjXYSeTuoG8Djp7W5mMIViPVDhFF+youwsrPKhdJdl0/S4qHEImF3ZmdJlyaLZbw+N6+c8ZU9kZz0bKsL'
    'kjvgybZw+gKIwWuZ5EG3vOR5qREl4AUwJHLnm7VOPO+GDv0Hfgi8tcTV0sPIXw2oFcaMXcYZSJRHeG8vW0YohX45CqMWa5ZaMvFH9lmkZ2kbSmvbQV4bKVSS'
    'vgnDlLaigWzlylgJplQHNFYMiSu8Y26GnA0uVQRTzgDhLm9jj3w2pnU4NhfnJV3X2vr3bdWjJa/n1hb7yZLtJkKAKGZbkmo033rwhzInDRahr1EE37ZKujew'
    'UFq+5R76c3WXk70hln5wupS1dAZwYZWsXBGj0CLxQC57CNV801K1Ekp97wfF+HV44LGS/z8MnRZ+8VhveOwzyPKMelFlH5i2s3rJoaneer9j4ReZHIqHe+ri'
    'g2aYGCwWSk1VNGTgEgabBES9qrWICxxw4vH5/sBoxKJ6tYg4TMVP8DmPfwAdroWIraCQLcocFI9Q9G3+KeRomZEU8n2OcHZ5Q+sA6ml1y7rm526kUdbHzsT0'
    'GMAk3Imf5OUhnQhlxoe9pYTdywCg/KMh/PpuvKLr5G+6v1tC0cCjAs7LogKIVtmP5h/UfSyzCnRQyTB0LvX9r6EU+gQqybLIBcHoJuno0i3wvPLME0QUi3Yt'
    'tyR5Qayj/1YxZr1tM75pFU1N+IigWlAHwiB5udqwM98BIo8/AonKJDndIOFDEctB4gzlacJVwL2jKl6+acRytyNlx+pSO0Kc81LsHzqkTh+zB+fqlqNYnSi5'
    'CW2VJU/Z7Xg/QYD3RtNrF02vFeXdg6dXa+HSLUbxg5MtNxHIZo7QNdgXChvtGr136cO/YWifAO0nJE3frbXDcGKF4BlrjD2vCY0T3b/hPW4ibjTZY33a3ASD'
    '1sTuSpVb6ZuNS+qWYMeTOmWLGhT8C8Ut8qXRPcQHk1/RvAfnIRI5qXJUBqJbL0S+cj9k22tPz8wpfrCThFAzeoM+LO2Z5p+vZgsQR5hEHT7E8gPG8K1u6n2E'
    'H0YM5lBCF4q/LEwa4HVZizuBmBg4ivQiqZ0yVyqNfrviRTWKuga4k2cyCrTif9ZGF8WqlWdBfrwtHOeklVjHBdD8dwnjMqKvZsbUZZfX1CyikRlWGu1XATvt'
    'fNiNYkVhgQS3dENe9zf6YYwWrowIsgA+zUDDjvRPyXzAuri8kUkyXWIG9D2PiZFOxkMHELWsA2V9JT8og6UTNtmRi8n3yM7N3zv2Q/IG28K78KREyl4UdR5b'
    'nZVlnZL//du+iA+sloZAs4uEELAk9hs2KVMgc4eYI77jAEjYRFE558ztuaDKCYyZxeHwHZyexdQg2FmyNUSeKN9J7Hri5YR6UfslgDYlTXumGxVrMtF2SD4r'
    'GzFBGc1aebT3d+3L8X3nyJpWK5ch5+Ub7c7BtkSDWz6xhwMBAl78vCAH6o/clhuGmXfdo+CKm6edaOyFMqGjqQzG7A1Xbjsi31XX/oEzLKWFeqPgJfu+q5Xa'
    'spiAvb0dR2aUA3qtbH3RVykJzBrVy1RBbnCogYKwvZdbxWpFL/wMle93dyOkodq4H7VRyYp4O1xyv81aHINk9YWCV2nhwkQKfBMc0jOgN3xbjA8gj0BGutNy'
    '3LrhFp8yTRz9zg197g1f5yWrKWVFoVqD/xR2T/gd2BDTgtWouCl3zqFbGSOJqooUapSSpkqpUTgSjUk8Slgr8YaVr3uTZHfTLId2BGubQ8QNYF5MbuKwpweE'
    'qr2WTCvFY7QDrFER8t6rusr+hHyqg5/aMYsAllSa1UIzy4dGsV9qul4HBq0g0NnSWyEHyzLAP7Aw/jfPfu95q4vP4un9p0dZAIGgRGVNie7zTIn0m+0QnSfR'
    'PpsWF4ZBywfhhhifAtMpxmW311rhJzml9UWXiL5D+/12qIz9j6oS6ozrcNh8uTzzoTNDUGeOMaFGn2eDhNe3OHZ/F0FczO7wU1u6OmfZ/cF151LTuEXDs7Pm'
    'z12colj00DPElOOjJ65ZgnLJ3icvRMa7xkB0luV+Fx/NG+K1wKTE7UAn7trCFwRVBkljse1t4VEcXCyFxa9pwnFtktkm/DLqTYFmwtvH1joF4mpGbaOzgRhJ'
    'gDjiM71xlnDJ7AKS5fBfWfKTD4uIqjwMb+Nwn/cyLrhHtCMfjPSlaObaf5Cr7x+Qnh7AA81y6jxQ7Mvfg8jsuFkzBEUQlZ2rzRmU/AAAKmITJ5a8k30AAdfj'
    'AZ+gEkwQV7CxxGf7AgAAAAAEWVo=')



# ---- Atakan Aldemir, "QCC: Carry Paths and Phase Budgets" V1 (public Kaggle notebook, Dec 28 2026, run 389564710,
# Apache-2.0), code cell 5, carried unchanged. On V5: measure q28 early when b108 = b610 = 0 (b1504), keep
# m = maj(...) on the emptied q33 and rebuild R with one CCX only when b584 asks for it: -1/8 expected Toffoli.
# Offsets count the 23 register declarations of the kmx text.
V6_SHA = '2f3501ecf914d515b5139d9d0c55754ffa69bb3739bfe6f9d60229119a89dcf2'


def carry_paths(p):
    def branch(k, body):
        return [f'PUSH_CONDITION if b{k}', *body, 'POP_CONDITION']
    assert len(p) == 33153 and not any(f'b{i}' in x for i in range(1504, 1509) for x in p)
    change = {}

    def patch(l, r, t):
        assert l not in change
        change[l] = (r, t)

    def choose(yes, no):
        return branch(1504, yes) + ['BIT_INVERT b1504'] + branch(1504, no) + ['BIT_INVERT b1504']
    # The phase of the last carry pair disappears if both upper corrections are off.
    patch(19494, 19494, ['BIT_INVERT b108', 'BIT_INVERT b610'] + branch(108, ['BIT_INVERT b1504 if b610'])
          + ['BIT_INVERT b610', 'BIT_INVERT b108'])
    early = ['CX q18 q28', 'X q28', 'CX q33 q28', 'HMR q28 b1505',
             'BIT_INVERT b1506 if b107', 'BIT_INVERT b1506 if b1505',
             'CZ q17 q26 if b1506', 'CZ q17 q34 if b1506', 'CZ q26 q34 if b1506', 'CX q34 q26', 'CX q17 q26']
    # m is a function of the sum bits only. Move it into the newly emptied q33.
    m = ['X q13'] + [s.replace('q34', 'q33') for s in p[20653:20661]] + ['X q13']
    rec = ['CX q33 q16', 'CX q33 q26', 'CCX q16 q26 q28', 'CX q33 q26', 'CX q33 q16', 'CX q16 q28']
    mids = m + ['X q28', 'CX q15 q28', 'CX q17 q28', 'NEG if b1505', 'Z q15 if b1505', 'Z q17 if b1505'] + branch(584, rec)
    for k in (-580, 0):
        i = 20506 + k
        assert p[i:i+24] == p[20506:20530]
        patch(i, i + 24, choose(early, p[i:i+24]))
        for j in (20545 + k, 20550 + k):
            assert p[j] in ('X q28', 'CX q33 q28')
            patch(j, j + 1, ['BIT_INVERT b1504', p[j] + ' if b1504', 'BIT_INVERT b1504'])
    for i in [19976, 20554]:
        assert p[i] == 'HMR q33 b584'
        patch(i, i + 1, [p[i]] + branch(1504, mids))
    patch(20653, 20661, choose(['SWAP q33 q34'], p[20653:20661]))
    assert p[20668] == 'HMR q28 b590'
    patch(20668, 20669, ['BIT_INVERT b1507', 'BIT_INVERT b584'] + branch(1504, ['BIT_INVERT b1507 if b584'])
          + ['BIT_INVERT b584', 'HMR q28 b590 if b1507', 'BIT_INVERT b590 if b1505'])
    last = 0
    out = []
    for i, (end, rows) in sorted(change.items()):
        assert last <= i
        out += p[last:i] + rows
        last = end
    return out + p[last:]


def check_interface():
    """Atakan Aldemir's cell 1: the early and late paths agree on the boundary (4,096 cases)."""
    from itertools import product
    def maj(x, y, z):
        return (x & y) ^ (x & z) ^ (y & z)
    trials = 0
    for a, j, b, n, h, c, l, f in product(range(2), repeat=8):
        m = h ^ ((h ^ a) & (l ^ a))
        r = b ^ ((b ^ m) & (n ^ m))
        W = 1 ^ a ^ j ^ r
        carry = maj(j, c, f)
        before = W ^ carry
        for read, phase, need, last in product(range(2), repeat=4):
            original = (phase & carry) ^ (need & last & r)
            early = ((read & before) ^ ((phase ^ read) & carry)
                     ^ (read & (1 ^ a ^ j)) ^ ((read ^ (need & last)) & r))
            assert original == early
            trials += 1
    return trials


# ---- Atakan Aldemir, "QCC: Carry Paths and Phase Budgets" V2-V4 (public Kaggle notebook, Dec 29 2026, runs 389859546,
# 389993095, 390122857, Apache-2.0) and "QCC: Measure Early, Fix the Phase Later" V1 (Dec 30 2026, Apache-2.0): the
# text edits and local checks of their code cells 7, 9-10, 12-13 and 8-9, carried unchanged. V2's second route is
# Kaliden Aiarys's conditional second carry ("QCC: When a second carry pays off", run 389790184, Apache-2.0).
# V6 2f3501ec (1,386.59) -> V7 694e6a31 (V2, -3/128) -> V8 a57c3cac (V3, three carry chains share eight products and
# a half-time CCZ, -1/2) -> V9 2815380b (V4, the second carry computed directly, -1) -> V10 9b6fc658 (measure a
# temporary carry early and repair both signs later, -1/2): 1,384.57 expected Toffolis, 36 qubits.
V7_SHA = '694e6a31d0301f6eedc2d390160609d22b3179f984af0a60bc1eaabec8ce784b'
V8_SHA = 'a57c3cacf04c47b6b8c7923cb2b9724a7a46c9130d5379731a246d271bdad9ca'
V9_SHA = '2815380b54e80166ebe70a2674de46e172624c58b1da6eab5eea4da8339be846'
V10_SHA = '9b6fc658b5d051784c07a81ae613939778c35a05647e8e09f80ca6fbe9670bb0'
V11_SHA = '54879dd23bfb291e5bb74963ac31430bacc6dbb319b57ec6a978a92be398b0fe'
V12F_SHA = '1cfa2a721d0c22676dfacfcb7e72eb68e003c2a398308d2e90f82ad2a2f49e3f'   # Measure Early V4 (sign fusion)


def second_route(v):
    # Conditional second-carry recipe credited to Kaliden Aiarys, Apache-2.0.
    def cond(bit,body):
        return [f'PUSH_CONDITION if b{bit}',*body,'POP_CONDITION']
    def signs(pairs):
        return [f'CZ q{x} q{y}' if x!=y else f'Z q{x}' for x,y in pairs]
    front=[(17,18),(17,19),(17,21),(17,32),(17,34),(18,19),(18,20),(18,33),(19,20),(19,32),(19,33),(19,34),(19,35),(20,20),(20,33),(20,34),(20,35),(21,21),(32,33),(32,34),(33,33),(34,34)]
    back=[(17,32),(18,34),(21,32)]
    test=['BIT_INVERT b1499','BIT_INVERT b1499 if b116','BIT_INVERT b1499 if b610','BIT_INVERT b340','BIT_INVERT b1501']
    test+=cond(399,cond(340,cond(1501,['BIT_INVERT b1498 if b1499'])))
    test+=['BIT_INVERT b1501','BIT_INVERT b340']
    basis=['CX q18 q17','CX q19 q17','CX q20 q17','CX q19 q21']
    sign=basis+['CCZ q17 q21 q19']+basis[::-1]
    flip=['BIT_INVERT b399 if b1498']
    patches={18952:test+cond(1498,signs(front)),19166:['CZ q19 q32 if b1498'],19254:['BIT_INVERT b482']+cond(482,cond(1498,sign))+['BIT_INVERT b482'],19501:flip,20167:cond(1498,signs(back)),20730:flip}
    assert all('b1498' not in s and 'b1499' not in s for s in v)
    res=v[:]
    for i in sorted(patches,reverse=True):res[i:i]=patches[i]
    return res


# V3: the 195 patterns q14..q21 take over all 3,133,452 inputs (a test fixture), and the 8-product rewrite of the
# window [32106, 32282) of the V2 text (offsets include the 23 register declarations).
RIPPLE_PATTERNS = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 44, 45, 46, 47, 48, 49, 50,
    51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77, 78,
    79, 80, 81, 83, 85, 87, 96, 101, 105, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118, 119, 120, 121, 122, 123,
    124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143, 144, 145, 146,
    147, 148, 149, 150, 151, 152, 154, 156, 158, 164, 165, 166, 167, 168, 169, 170, 171, 172, 173, 174, 175, 176, 177,
    178, 179, 180, 181, 182, 183, 184, 185, 186, 187, 188, 189, 190, 191, 192, 193, 194, 195, 196, 197, 198, 199, 200,
    201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215, 216, 217, 219, 223, 225, 229, 230, 231,
    232, 233, 234, 235, 236, 237, 238, 239, 240, 241, 242, 243, 244, 245, 246, 247, 248, 249, 250, 251, 252, 253, 254,
    255]
RIPPLE_REWRITE = ['CCX q20 q15 q25', 'CX q25 q20', 'CX q25 q14', 'CX q16 q14', 'CX q14 q20', 'CCX q14 q20 q26',
    'CX q14 q20', 'CX q16 q14', 'CX q25 q14', 'CX q25 q20', 'CX q26 q17', 'CX q25 q14', 'CX q21 q17', 'CX q16 q14',
    'CCX q17 q14 q27', 'CX q16 q14', 'CX q21 q17', 'CX q25 q14', 'CX q26 q17', 'CX q27 q16', 'CX q21 q17',
    'CX q21 q16', 'CX q17 q16', 'CCX q16 q17 q28', 'CX q17 q16', 'CX q21 q16', 'CX q21 q17', 'CX q27 q16',
    'CX q28 q16', 'CX q28 q14', 'CX q27 q14', 'CX q26 q16', 'CX q26 q14', 'CX q25 q16', 'CX q25 q14', 'CX q21 q14',
    'CX q20 q16', 'CX q18 q16', 'CX q18 q14', 'CX q17 q16', 'CX q16 q14', 'CCX q16 q14 q30', 'CX q16 q14',
    'CX q17 q16', 'CX q18 q14', 'CX q18 q16', 'CX q20 q16', 'CX q21 q14', 'CX q25 q14', 'CX q25 q16', 'CX q26 q14',
    'CX q26 q16', 'CX q27 q14', 'CX q28 q14', 'CX q28 q16', 'CX q28 q17', 'CCX q17 q18 q31', 'CX q28 q17',
    'CX q31 q16', 'CX q31 q14', 'CX q30 q16', 'CX q28 q16', 'CX q28 q14', 'CX q27 q16', 'CX q21 q16', 'CX q21 q14',
    'CX q20 q14', 'CX q19 q16', 'CX q19 q14', 'CX q18 q16', 'CX q18 q14', 'CX q17 q14', 'CX q14 q16',
    'CCX q14 q16 q32', 'CX q14 q16', 'CX q17 q14', 'CX q18 q14', 'CX q18 q16', 'CX q19 q14', 'CX q19 q16',
    'CX q20 q14', 'CX q21 q14', 'CX q21 q16', 'CX q27 q16', 'CX q28 q14', 'CX q28 q16', 'CX q30 q16', 'CX q31 q14',
    'CX q31 q16', 'CX q32 q16', 'CX q32 q14', 'CX q28 q16', 'CX q27 q16', 'CX q21 q14', 'CX q20 q14', 'CX q19 q14',
    'CX q18 q16', 'CX q14 q16', 'CCX q14 q16 q33', 'CX q14 q16', 'CX q18 q16', 'CX q19 q14', 'CX q20 q14',
    'CX q21 q14', 'CX q27 q16', 'CX q28 q16', 'CX q32 q14', 'CX q32 q16', 'PUSH_CONDITION if b340', 'NEG', 'Z q14',
    'Z q20', 'Z q21', 'CZ q21 q14', 'CZ q21 q19', 'CZ q21 q20', 'POP_CONDITION', 'X q33', 'X q20', 'X q16', 'X q14',
    'CX q33 q31', 'CX q33 q19', 'CX q32 q33', 'CX q32 q31', 'CX q32 q19', 'CX q32 q18', 'CX q32 q16', 'CX q32 q14',
    'CX q31 q33', 'CX q31 q30', 'SWAP q32 q31', 'CX q30 q32', 'CX q30 q19', 'CX q28 q33', 'CX q28 q18',
    'SWAP q32 q28', 'CX q27 q26', 'CX q27 q21', 'CX q27 q19', 'CX q26 q27', 'CX q26 q21', 'CX q26 q19', 'CX q26 q18',
    'CX q25 q21', 'CX q25 q19', 'CX q25 q16', 'CX q21 q33', 'CX q21 q19', 'CX q21 q18', 'CX q21 q17', 'SWAP q30 q21',
    'CX q20 q33', 'CX q20 q30', 'CX q20 q18', 'CX q20 q17', 'CX q20 q16', 'CX q20 q14', 'CX q19 q31', 'CX q19 q18',
    'CX q19 q16', 'CX q19 q14', 'CX q18 q21', 'CX q18 q16', 'CX q18 q14', 'SWAP q20 q18', 'CX q17 q33', 'CX q17 q31',
    'CX q17 q30', 'CX q16 q31', 'CX q16 q28', 'CX q16 q19', 'CX q16 q14', 'SWAP q18 q16', 'CX q15 q25', 'CX q14 q26',
    'CX q14 q21', 'CX q14 q20', 'CX q14 q17', 'SWAP q16 q14', 'HMR q33 b0', 'PUSH_CONDITION if b0', 'CZ q18 q14',
    'CZ q18 q15', 'CZ q18 q16', 'CZ q18 q17', 'CZ q19 q18', 'CZ q21 q20', 'CZ q25 q18', 'CZ q26 q19', 'CZ q27 q18',
    'CZ q28 q19', 'CZ q28 q21', 'CZ q30 q14', 'CZ q30 q15', 'CZ q30 q16', 'CZ q30 q17', 'CZ q30 q25', 'CZ q30 q27',
    'CZ q31 q19', 'CZ q32 q18', 'CZ q32 q30', 'POP_CONDITION', 'HMR q32 b0', 'PUSH_CONDITION if b0', 'CZ q20 q14',
    'CZ q20 q15', 'CZ q20 q16', 'CZ q20 q17', 'CZ q25 q20', 'CZ q27 q20', 'CZ q30 q14', 'CZ q30 q15', 'CZ q30 q16',
    'CZ q30 q17', 'CZ q30 q25', 'CZ q30 q27', 'CZ q31 q14', 'CZ q31 q15', 'CZ q31 q16', 'CZ q31 q17', 'CZ q31 q25',
    'CZ q31 q27', 'POP_CONDITION', 'HMR q31 b0', 'PUSH_CONDITION if b0', 'CZ q17 q14', 'CZ q17 q15', 'CZ q19 q16',
    'CZ q19 q17', 'CZ q19 q18', 'CZ q21 q18', 'CZ q21 q19', 'CZ q25 q17', 'CZ q26 q14', 'CZ q26 q15', 'CZ q26 q19',
    'CZ q26 q25', 'CZ q28 q19', 'CZ q28 q21', 'CZ q30 q16', 'CZ q30 q17', 'CZ q30 q26', 'POP_CONDITION', 'HMR q30 b0',
    'PUSH_CONDITION if b0', 'CX q28 q20', 'CX q20 q19', 'CCZ q18 q19 q20', 'CX q20 q19', 'CX q28 q20', 'NEG', 'Z q14',
    'Z q15', 'CZ q15 q14', 'Z q16', 'CZ q16 q14', 'CZ q16 q15', 'Z q17', 'Z q18', 'CZ q18 q16', 'CZ q18 q17', 'Z q19',
    'CZ q19 q18', 'Z q20', 'CZ q20 q19', 'Z q21', 'CZ q25 q16', 'CZ q26 q18', 'CZ q28 q19', 'POP_CONDITION',
    'HMR q28 b0', 'PUSH_CONDITION if b0', 'CZ q18 q16', 'CZ q18 q17', 'CZ q26 q18', 'POP_CONDITION', 'HMR q27 b0',
    'PUSH_CONDITION if b0', 'CZ q16 q14', 'CZ q16 q15', 'CZ q25 q16', 'POP_CONDITION', 'HMR q26 b0',
    'PUSH_CONDITION if b0', 'CZ q17 q16', 'POP_CONDITION', 'HMR q25 b0', 'PUSH_CONDITION if b0', 'CZ q15 q14',
    'POP_CONDITION', 'PUSH_CONDITION if b2', 'NEG', 'Z q20', 'Z q21', 'CZ q21 q20', 'POP_CONDITION',
    'PUSH_CONDITION if b4', 'NEG', 'Z q20', 'Z q21', 'CZ q21 q20', 'POP_CONDITION']


def ripple_signs(tape):
    """Wires and the coefficient of every measurement sign on the 195 patterns (bit-packed)."""
    patterns = RIPPLE_PATTERNS
    one=(1<<len(patterns))-1
    values=[0]*36
    for j in range(8):
        values[14+j]=sum(((x>>j)&1)<<i for i,x in enumerate(patterns))
    signs={2:0,4:0,340:0}
    cond=None
    fresh=10000
    half=0
    for line in tape:
        op,*args=line.split()
        wires=[int(z[1:])for z in args if z.startswith('q')]
        if op=='PUSH_CONDITION':
            assert cond is None
            cond=int(args[-1][1:]) or fresh
        elif op=='POP_CONDITION':
            assert half==0
            cond=None
        elif op in ('X','CX','CCX'):
            v=one
            for w in wires[:-1]:v &= values[w]
            values[wires[-1]] ^= v
        elif op=='SWAP':
            a,b=wires
            values[a],values[b]=values[b],values[a]
        elif op=='HMR':
            assert args[-1]=='b0'
            fresh+=1
            signs[fresh]=values[wires[0]]
            values[wires[0]]=0
        elif op in ('Z','CZ','CCZ','NEG','Z_POW'):
            key=cond if cond is not None else int(args[-1][1:])
            v=one
            for w in wires:v &= values[w]
            if op=='Z_POW':
                if float(args[-1])==1.5:signs[key]^=v
                else:assert float(args[-1])==.5
                signs[key]^=half&v
                half^=v
            else:signs[key]^=v
        else:raise ValueError(op)
    assert not half and not any(signs[i]for i in signs if i>10000)
    return values, [signs[i] for i in (2,4,340)]


def three_carries(compiled):
    """V3 on the V2 text: nine products -> eight and one CCZ on half the shots (-1/2 expected Toffoli)."""
    lo, hi = 32106, 32282
    block = compiled[lo:hi]
    assert block[0]=='CCX q20 q15 q26' and compiled[hi]=='CX q22 q34'
    assert sum(g.startswith("CCX ") for g in block)==9
    assert [s.split()[0] for s in RIPPLE_REWRITE].count("CCX")==8
    assert ripple_signs(block)==ripple_signs(RIPPLE_REWRITE)
    return compiled[:lo]+RIPPLE_REWRITE+compiled[hi:]


# V4: the 256 projected patterns of wires 7, 8, 10-14, 25-28 just before instruction 28,925 (a test fixture), and the
# three edits of the V3 text.
CARRY_KEYS = [7, 8, 10, 11, 12, 13, 14, 25, 26, 27, 28]
CARRY_ROWS = [11, 12, 20, 31, 39, 85, 86, 96, 105, 106, 109, 110, 113, 114, 115, 120, 149, 150, 160, 169, 170, 173,
    174, 177, 178, 179, 184, 203, 204, 212, 223, 231, 256, 259, 260, 261, 263, 273, 298, 301, 310, 322, 328, 331, 332,
    335, 350, 377, 386, 392, 395, 396, 399, 414, 441, 448, 451, 452, 453, 455, 465, 490, 493, 502, 515, 520, 539, 540,
    548, 549, 550, 559, 567, 569, 570, 573, 574, 577, 578, 624, 641, 642, 688, 707, 712, 731, 732, 740, 741, 742, 751,
    759, 761, 762, 765, 766, 774, 784, 786, 787, 788, 791, 814, 841, 853, 856, 859, 860, 863, 865, 890, 893, 905, 917,
    920, 923, 924, 927, 929, 954, 957, 966, 976, 978, 979, 980, 983, 1006, 1024, 1033, 1034, 1037, 1038, 1041, 1042,
    1043, 1048, 1067, 1068, 1076, 1087, 1095, 1141, 1142, 1159, 1205, 1206, 1216, 1225, 1226, 1229, 1230, 1233, 1234,
    1235, 1240, 1259, 1260, 1268, 1279, 1305, 1312, 1315, 1316, 1317, 1319, 1329, 1354, 1357, 1366, 1378, 1384, 1387,
    1388, 1391, 1406, 1418, 1421, 1430, 1442, 1448, 1451, 1452, 1455, 1470, 1497, 1504, 1507, 1508, 1509, 1511, 1521,
    1552, 1571, 1576, 1595, 1596, 1604, 1605, 1606, 1615, 1623, 1625, 1626, 1629, 1630, 1633, 1634, 1668, 1669, 1670,
    1679, 1687, 1689, 1690, 1693, 1694, 1697, 1698, 1744, 1763, 1768, 1787, 1788, 1793, 1818, 1821, 1830, 1840, 1842,
    1843, 1844, 1847, 1870, 1897, 1909, 1912, 1915, 1916, 1919, 1934, 1961, 1973, 1976, 1979, 1980, 1983, 1985, 2010,
    2013, 2022, 2032, 2034, 2035, 2036, 2039]
CARRY_PATCHES = [[28925, 28942, ['CX q7 q27', 'CX q8 q27', 'CX q12 q27', 'CX q26 q27', 'CCX q11 q27 q32',
    'CX q26 q27', 'CX q12 q27', 'CX q8 q27', 'CX q7 q27', 'CX q11 q32', 'CX q12 q32', 'CX q13 q32', 'CX q26 q32',
    'CX q28 q32', 'CX q10 q26', 'CX q10 q11', 'X q10', 'X q11']], [29008, 29018, ['SWAP q27 q9']], [29248, 29295,
    ['HMR q32 b0', 'PUSH_CONDITION if b0', 'NEG', 'Z q8', 'CZ q8 q7', 'CZ q9 q7', 'CZ q9 q8', 'Z q10', 'CZ q10 q8',
    'CZ q11 q7', 'CZ q11 q8', 'CZ q11 q10', 'CZ q12 q9', 'CZ q12 q11', 'Z q13', 'CZ q13 q11', 'CZ q13 q12', 'Z q25',
    'CZ q25 q11', 'CZ q25 q12', 'CZ q26 q8', 'CZ q26 q9', 'CZ q28 q7', 'CZ q28 q8', 'POP_CONDITION', 'HMR q9 b0',
    'PUSH_CONDITION if b0', 'Z q8', 'CZ q8 q7', 'Z q10', 'CZ q10 q7', 'CZ q11 q10', 'Z q12', 'Z q26', 'CZ q26 q8',
    'CZ q26 q11', 'POP_CONDITION']]]


def check_carry(rows, keys, patches, reference):
    """Atakan Aldemir's bit-packed check of the direct carry on the observed input projection."""
    from itertools import product
    one = (1 << len(rows)) - 1
    start = [0]*36
    for j, k in enumerate(keys):
        start[k] = sum(((v >> j) & 1) << i for i, v in enumerate(rows))

    def affine_product(lines, q):
        q = q.copy()
        for line in lines:
            op, *fields = line.split()
            wires = [int(x[1:]) for x in fields]
            y = one
            for j in wires[:-1]:
                y &= q[j]
            assert op in ('X', 'CX', 'CCX')
            q[wires[-1]] ^= y
        return q

    old = affine_product(reference[28925:28942], start)
    new = affine_product(patches[0][2], start)
    assert old[32] == new[32]
    assert all(old[k] == new[k] for k in range(36) if k not in (9, 27))
    assert new[9] == 0 and new[27] == start[27]
    q = affine_product(reference[28945:28967], new)
    assert patches[1][2] == ["SWAP q27 q9"]
    q[9], q[27] = q[27], q[9]
    q[27], q[32] = q[32], q[27]
    assert q[27] == old[32]
    untouched = (7,8,9,10,11,12,13,25,26,27,28)
    for line in reference[29019:29197]:
        op, *args = line.split()
        if op in ("X", "CX", "CCX", "HMR", "SWAP"):
            targets = args[:1] if op == "HMR" else args if op == "SWAP" else args[-1:]
            assert all(int(w[1:]) not in untouched for w in targets)
    for outcomes in product((0, 1), repeat=3):
        bits = iter(outcomes)
        scratch = q.copy()
        scratch[33] = scratch[34] = scratch[35] = 0
        stack = [True]
        for line in reference[29197:29247]:
            op, *args = line.split()
            if op == 'HMR':
                m = next(bits)
                scratch[int(args[0][1:])] = 0
            elif op == 'PUSH_CONDITION':
                stack.append(stack[-1] and m)
            elif op == 'POP_CONDITION':
                stack.pop()
            elif stack[-1] and op in ('X','CX','CCX'):
                scratch = affine_product([line], scratch)
            else:
                assert op in ('Z','CZ','Z_POW','X','CX','CCX')
        assert stack == [True]
        assert all(scratch[k] == q[k] for k in untouched)
    q[27], q[32] = q[32], q[27]
    signs = []
    for line in patches[2][2]:
        op, *args = line.split()
        if op == "HMR":
            k = int(args[0][1:])
            signs.append(q[k])
            q[k] = 0
        elif op in ("Z", "CZ", "NEG"):
            term = one
            for w in args:
                term &= q[int(w[1:])]
            signs[-1] ^= term
        else:
            assert op in ("PUSH_CONDITION", "POP_CONDITION")
    assert q[32] == q[9] == q[27] == 0 and signs == [0, 0]
    return len(rows)


def direct_carry(compiled):
    """V4 on the V3 text: c = x11 (x7+x8+x12+x26+x27) + x11+x12+x13+x26+x28 on the reachable states, so the first two
    carries take one product instead of two (-1 Toffoli on every shot)."""
    check_carry(CARRY_ROWS, CARRY_KEYS, CARRY_PATCHES, compiled)
    assert sum(line.startswith("CCX ") for line in compiled) == 1507
    compiled = list(compiled)
    for lo, hi, replacement in reversed(CARRY_PATCHES):
        compiled[lo:hi] = replacement
    assert sum(line.startswith("CCX ") for line in compiled) == 1506
    return compiled


# Measure Early: start, exclusive stop and replacement on the V4 text read back from its KMB (33,438 lines).
DELAY_EDITS = [[27103, 27124, ['CX q21 q25']], [27234, 27234, ['HMR q35 b25', 'CX q20 q28', 'CX q0 q28', 'CX q31 q28',
    'CX q34 q20', 'CCX q20 q28 q35', 'CX q34 q35', 'CX q34 q20', 'CX q31 q28', 'CX q0 q28', 'CX q20 q28',
    'CX q35 q25']], [27248, 27261, ['HMR q9 b26']], [27281, 27294, ['PUSH_CONDITION if b25', 'CZ q9 q20', 'CZ q9 q27',
    'CZ q20 q27', 'POP_CONDITION', 'PUSH_CONDITION if b26', 'CX q31 q28', 'X q28', 'CZ q21 q28', 'CX q21 q28',
    'CZ q9 q28', 'CX q9 q20', 'CX q9 q27', 'CCZ q20 q27 q28', 'CX q9 q27', 'CX q9 q20', 'CX q21 q28', 'X q28',
    'CX q31 q28', 'POP_CONDITION']], [27321, 27327, []]]


def check_delayed_terms(reference, edits):
    """Atakan Aldemir's window check: all 16,384 assignments of the 14 active wires (q9, q35 clean), wires and every
    measurement sign compared, each fresh readout with its own sign."""
    from functools import reduce
    from operator import and_
    lo, hi = 27103, 27327
    window = reference[lo:hi]
    proposed = window.copy()
    for start, stop, lines in reversed(edits):
        assert lo <= start <= stop <= hi
        proposed[start-lo:stop-lo] = lines
    assert not any(set(row.split()) & {"b25", "b26"} for row in reference[hi:])

    def fields(line):
        terms, _, cond = line.partition(" if ")
        op, *args = terms.split()
        wires = [int(x[1:]) for x in args if x.startswith("q")]
        return op, wires, args[-1] if args else None, cond

    controls = {w for row in window + proposed for w in fields(row)[1]} - {9, 35}
    assert len(controls) == 14
    size = 1 << len(controls)
    one = (1 << size) - 1
    initial = [0]*36
    for j, wire in enumerate(sorted(controls)):
        block = 1 << j
        repeat = one // ((1 << (2*block)) - 1)
        initial[wire] = repeat * (((1 << block) - 1) << block)

    def run(lines):
        q = initial.copy()
        channel = None
        signs = {}
        readout = {}
        for i, row in enumerate(lines):
            op, w, arg, cond = fields(row)
            if op == "PUSH_CONDITION":
                assert channel is None
                channel = readout.get(cond, cond)
                previous = q.copy()
                low = high = 0
            elif op == "POP_CONDITION":
                assert channel is not None and q == previous and low == 0
                signs[channel] = signs.get(channel, 0) ^ high
                channel = None
            elif op == "X":
                q[w[0]] ^= one
            elif op == "CX":
                q[w[1]] ^= q[w[0]]
            elif op == "CCX":
                q[w[2]] ^= q[w[0]] & q[w[1]]
            elif op == "HMR":
                assert channel is None
                readout[arg] = ("outcome", i)
                signs[readout[arg]] = q[w[0]]
                q[w[0]] = 0
            else:
                assert op in ("Z", "CZ", "CCZ", "Z_POW") and channel is not None
                t = reduce(and_, (q[j] for j in w), one)
                if op != "Z_POW":
                    high ^= t
                elif arg == "0.5":
                    high ^= low & t
                    low ^= t
                else:
                    assert arg == "1.5"
                    low ^= t
                    high ^= low & t
        assert channel is None
        assert all(s == 0 for tag, s in signs.items() if isinstance(tag, tuple))
        return q, {key: s for key, s in signs.items() if s}

    assert run(window) == run(proposed)
    for gate, counts in (("CCX", (9, 8)), ("HMR", (6, 5)), ("CCZ", (0, 1))):
        assert tuple(sum(line.startswith(gate + " ") for line in tape)
                     for tape in (window, proposed)) == counts
    return size


def measure_early(rows):
    """Measure Early on the V4 text: compute the carry T once, measure B early to free q35 and C to free q9, and
    repair their signs with pairwise phases and one CCZ when C reads one (9 -> 8.5 expected Toffolis)."""
    assert len(rows) == 33438
    check_delayed_terms(rows, DELAY_EDITS)
    rows = list(rows)
    for start, stop, replacement in reversed(DELAY_EDITS):
        rows[start:stop] = replacement
    assert sum(s.startswith("CCX ") for s in rows) == 1505
    return rows


def e1073_bytes():
    blob = base64.b64decode(E1073_XZ_B64, validate=True)
    assert hashlib.sha256(blob).hexdigest() == E1073_XZ_SHA
    data = lzma.decompress(blob, memlimit=48 * 2 ** 20)
    assert hashlib.sha256(data).hexdigest() == E1073_SHA
    return data


def _lines(km, data):
    buf = BytesIO()
    km.Circuit.from_file(BytesIO(data), format='kmb').to_file(buf, format='kmx')
    return buf.getvalue().decode().splitlines()


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _write(km, lines, out):
    assert not any(line.split()[0] == 'R' for line in lines)   # no reset of garbage
    c = km.Circuit.from_file(BytesIO(('\n'.join(lines) + '\n').encode()), format='kmx')
    c.to_file(str(out), format='kmb')
    return _sha(out), c.num_qubits, len(c)


# ---- Sargis Khachatryan (avazaku), "Three CZs Beat Ten Gates" (Dec 30 2026, Apache-2.0), code cell 4 unchanged ----
# Each conditional phase block of at most eight wires is simulated on every row (phase exponent of i mod 4, wires
# restored); its sign is fitted by a quadratic form from the 0-, 1- and 2-hot rows and the fit is used only when every
# row agrees and it is shorter. On Measure Early: 530 blocks (515 ten-instruction majority signs -> three CZs), 3,630
# instructions fewer, 16 fits refused; the same Toffolis, T and rotations (54879dd2).
def run_phase(block, wires):
    import numpy as np
    rows = np.arange(1 << len(wires), dtype=np.int32)
    initial = {w: (rows >> i) & 1 for i, w in enumerate(wires)}
    bits = initial.copy()
    phase = np.zeros_like(rows)
    for line in block:
        op, *args = line.split()
        if 'if' in args:
            return
        if op == 'CX':
            a, b = args
            bits[b] = bits[b] ^ bits[a]
        elif op == 'X':
            bits[args[0]] = bits[args[0]] ^ 1
        elif op in ('Z', 'CZ', 'CCZ', 'NEG'):
            term = 1
            for w in args:
                term = term & bits[w]
            phase += 2 * term
        elif op == 'Z_POW' and args[1] in ('0.5', '1.5'):
            phase += (1 if args[1] == '0.5' else -1) * bits[args[0]]
        else:
            return
    if all(np.array_equal(bits[w], initial[w]) for w in wires):
        return phase % 4


def quadratic(sign, wires):
    gates = ['NEG'] if sign[0] else []
    for i, w in enumerate(wires):
        if sign[1 << i] ^ sign[0]:
            gates.append('Z ' + w)
    for i, j in combinations(range(len(wires)), 2):
        a, b = 1 << i, 1 << j
        if sign[a | b] ^ sign[a] ^ sign[b] ^ sign[0]:
            gates.append(f'CZ {wires[i]} {wires[j]}')
    return gates


def reduce_blocks(tape):
    import numpy as np
    result, edits, rejected = [], [], []
    start = 0
    for i, line in enumerate(tape):
        if not line.startswith('PUSH_CONDITION '):
            continue
        end = tape.index('POP_CONDITION', i + 1)
        body = tape[i + 1:end]
        wires = sorted({w for row in body for w in row.split() if w.startswith('q')})
        if not 1 <= len(wires) <= 8:
            continue
        phase = run_phase(body, wires)
        if phase is None or np.any(phase % 2):
            continue
        gates = quadratic(phase // 2, wires)
        replay = run_phase(gates, wires)
        wrong = np.flatnonzero(replay != phase)
        if len(wrong):
            rejected.append((i, wires, len(wrong), len(phase), int(wrong[0])))
            continue
        if len(gates) >= len(body):
            continue
        assert start <= i
        result.extend(tape[start:i + 1])
        result.extend(gates)
        start = end
        edits.append((i, len(body), len(gates), len(phase)))
    result.extend(tape[start:])
    return result, edits, rejected
# ---- end of Sargis Khachatryan's code ----


def three_czs(tape):
    """Sargis Khachatryan's block rewrite on the Measure Early text (read back from its KMB), with his checks."""
    slim, edits, rejected = reduce_blocks(tape)
    assert len(edits) == 530 and len(tape) - len(slim) == 3630 and len(rejected) == 16
    return slim


# ---- Atakan Aldemir, "QCC: Measure Early, Fix the Phase Later" V4 (Dec 31 2026, Apache-2.0), section 3B ----
# "Charge once when both signs are due": the early CCZ at 19,300 of Measure Early (sign E, flag b1498, b482 clear)
# is delayed to the phase window after the readout at 20,227; when the new readout b535 also asks for its sign, one
# CCZ supplies both (a GF(2) fit of the residual signs over ten live wires and two products). Expected saving 3/128
# Toffolis per shot (1cfa2a72). Code cells 13, 15, 17 and 18 unchanged except for the notebook-only display lines.
from functools import reduce
from operator import xor, and_
from itertools import combinations

def parse_tape(lines):
    for line in lines:
        raw, _, cond = line.partition(" if ")
        gate, *args = raw.split()
        yield gate, tuple(int(a[1:]) for a in args if a.startswith('q')), args[-1] if args else '', cond


def advance(tape, state, outcomes, ones, signs):
    # Outcomes are fixed in one trace. Each Python integer holds a wire for many inputs.
    q, b, stack = state
    q, b, stack = q.copy(), b.copy(), stack.copy()
    phase = paid = 0
    for op, w, bit, test in tape:
        live = stack[-1] and (not test or b.get(test, 0))
        if op == 'PUSH_CONDITION':
            stack.append(bool(live))
        elif op == 'POP_CONDITION':
            stack.pop()
        elif not live:
            continue
        elif op == 'HMR':
            b[bit] = outcomes.get(bit, 0)
            if signs and b[bit]:
                phase ^= q[w[0]]
            q[w[0]] = 0
        elif op == 'BIT_INVERT':
            b[bit] = 1 ^ b.get(bit, 0)
        elif op == 'X':
            q[w[0]] ^= ones
        elif op == 'CX':
            q[w[1]] ^= q[w[0]]
        elif op == 'CCX':
            q[w[2]] ^= q[w[0]] & q[w[1]]
            paid += 1
        elif op in ('SWAP', 'CSWAP'):
            t = q[w[-1]] ^ q[w[-2]]
            if op == 'CSWAP':
                t &= q[w[0]]
                paid += 1
            q[w[-1]] ^= t
            q[w[-2]] ^= t
        elif op in ('NEG', 'Z', 'CZ', 'CCZ'):
            if signs:
                s = ones
                for j in w:
                    s &= q[j]
                phase ^= s
                paid += (op == 'CCZ')
        else:
            assert not signs and op in ('Z_POW', 'REGISTER', 'APPEND_TO_REGISTER')
    return (q, {k:v for k,v in b.items() if v}, stack), phase, paid


def input_blocks(last_x):
    width = 1 << 16
    ones = (1 << width) - 1
    low = []
    for j in range(16):
        band = 1 << j
        low.append((((1 << band)-1) << band) * (ones // ((1 << (2*band))-1)))
    for first in range(0, last_x+1, width):
        active = (1 << min(width, last_x+1-first))-1
        if first == 0:
            active ^= 1   # x starts at 1
        q = low + [ones if (first >> j) & 1 else 0 for j in range(16,22)] + [0]*14
        yield q, active, ones


def collect_words(lines, last_x=3_133_452):
    # Group inputs by the ten local wires, without storing 3 million rows.
    tape = list(parse_tape(lines[:20227]))
    flags = dict(b399=1, b315=1, b571=1, b584=1, b546=1, b535=1)
    words = set()
    for q, active, ones in input_blocks(last_x):
        (state, bits, stack), _, _ = advance(tape, (q, {}, [True]), flags, ones, False)
        assert stack[-1] and bits['b1498'] and not bits.get('b482', 0)
        groups = {0:active}
        for j, wire in enumerate([15,16,17,18,19,20,21,28,34,32]):
            signal = state[wire]
            subgroups = {}
            for val, mask in groups.items():
                if mask & signal:
                    subgroups[val | (1 << j)] = mask & signal
                if mask & ~signal:
                    subgroups[val] = mask & ~signal
            groups = subgroups
        words.update(groups)
    return sorted(words)







def triangular(columns, target):
    # A column is an integer with one bit per distinct input word.
    pivots = {}
    for j, value in enumerate(columns):
        code = 1 << j
        while value:
            key = value.bit_length()
            if key not in pivots:
                pivots[key] = value, code
                break
            v, c = pivots[key]
            value ^= v
            code ^= c
    answer = 0
    while target:
        value, code = pivots[target.bit_length()]
        target ^= value
        answer ^= code
    return answer


def fit_phase(words, parities=((2350, 116), (844, 624))):
    x = [sum(((w >> j) & 1) << i for i, w in enumerate(words)) for j in range(10)]
    q15,q16,q17,q18,q19,q20,q21,q28,q34,q32 = x
    A = (q15^q16^q17^q18^q20) & (q28^q16^q17^q18^q20)
    B = (q16^q17^q18^q19) & (A^q32^q20)
    C = (B^q16^q19^q20^q21) & (q17^q19^q20^q21)
    early = (q17^q18^q19^q20) & (q19^q21) & q19
    late = ((C^B^q16^q17^q18^q19) & (q18^q20) & (q32^q19^q20^q21)) ^ (C & (q19^q32))
    x += [A,B]
    def parity(mask):
        return reduce(xor, (v for i,v in enumerate(x) if mask >> i & 1), 0)
    p,r = [parity(a) & parity(b) for a,b in parities]
    one = (1 << len(words))-1
    terms = [pair for degree in (0,1,2) for pair in combinations(range(1,13),degree)]
    basis = [reduce(int.__and__, (x[i-1] for i in indices), one) for indices in terms]
    solution = triangular(basis + [p & v for v in x] + [r & v for v in x], early ^ late ^ (p & r))
    k = (solution >> len(terms)) & 4095
    h = solution >> (len(terms)+12)
    # h*k is itself quadratic. Fit the free sign gates once h and k are fixed.
    solution = triangular(basis, early ^ late ^ ((p ^ parity(h)) & (r ^ parity(k))))
    extra = [list(t) for j,t in enumerate(terms) if solution >> j & 1]
    Q = reduce(xor, (v for j,v in enumerate(basis) if solution >> j & 1), 0)
    assert (((p ^ parity(h)) & (r ^ parity(k))) ^ Q) == (early ^ late)
    return [list(parities[0]),list(parities[1]),h,k,extra]


def pair_net(left, right):
    # Accumulate each parity into a pivot the second accumulation does not read.
    if not left - right:
        p, a, b = pair_net(right, left)
        return p, b, a
    a = min(left - right)
    b = min(right)
    p = [f'CX q{i} q{a}' for i in sorted(left - {a})]
    p += [f'CX q{i} q{b}' for i in sorted(right - {b})]
    return p, a, b

def fused_sign(original, certificate):
    (a,b), (c,d), h,k, extra = certificate
    wires = [15,16,17,18,19,20,21,28,34,32,25,33]
    def subset(mask):
        return {q for j,q in enumerate(wires) if mask >> j & 1}
    p,i,j = pair_net(subset(a), subset(b))
    r,u,v = pair_net(subset(c), subset(d))
    mix = [f'CX q{s} q35' for s in sorted(subset(h))]
    result = ['CX q32 q25']
    result += p + [f'CCX q{i} q{j} q35'] + p[::-1]
    result += mix + r + [f'CCZ q{u} q{v} q35'] + r[::-1]
    result += [f'CZ q{s} q35' for s in sorted(subset(k))]
    result += mix[::-1] + ['HMR q35 b536'] + p
    result += [f'CZ q{i} q{j} if b536'] + p[::-1]
    for term in extra:
        gate = ('NEG','Z','CZ')[len(term)]
        result.append(gate + ''.join(f' q{wires[t-1]}' for t in term))
    result += ['CX q32 q25'] + original[20285:20307]
    return result

def fuse_early(original, certificate):
    assert len(original) == 33419
    assert original[19300] == 'CCZ q17 q21 q19'
    assert original[20227] == 'HMR q33 b535'
    assert original[20275] == 'CCZ q16 q18 q32 if b535'
    assert original[20317] == 'HMR q35 b536'
    assert not any(' b1507' in g for g in original[:20327])
    tag = ['BIT_INVERT b482', 'PUSH_CONDITION if b482', 'BIT_INVERT b1507 if b1498',
           'POP_CONDITION', 'BIT_INVERT b482']
    # b1498 implies that the live b399 at 20167 is one. Its old b1500 and b1501 are zero.
    old = original[20251:20327]
    late = tag + ['PUSH_CONDITION if b1507', 'PUSH_CONDITION if b535']
    late += fused_sign(original, certificate)
    late += ['POP_CONDITION','BIT_INVERT b535','PUSH_CONDITION if b535']
    late += original[19296:19305]
    late += ['POP_CONDITION','BIT_INVERT b535','POP_CONDITION']
    late += ['BIT_INVERT b1507','PUSH_CONDITION if b1507'] + old
    late += ['POP_CONDITION','BIT_INVERT b1507'] + tag
    return original[:19293] + original[19308:20251] + late + original[20327:]

def replay_inverse(before, after, last_x=3_133_452):
    cut, end = 19293, 20327
    assert before[:cut] == after[:cut] and before[end:] == after[end+len(after)-len(before):]
    prefix = list(parse_tape(before[:cut]))
    left = list(parse_tape(before[cut:end]))
    right = list(parse_tape(after[cut:end+len(after)-len(before)]))
    negative = left.copy()
    del negative[19300-cut]
    changes = {}
    exposed = 0
    for q, active, ones in input_blocks(last_x):
        outcomes = dict(b399=1, b315=1, b571=1, b584=1, b546=1)
        start = advance(prefix, (q, {}, [True]), outcomes, ones, False)[0]
        assert start[1]['b1498'] and not start[1].get('b482', 0)
        for early, late, reset in [(1,1,0), (1,1,1), (1,0,0), (0,1,1)]:
            if not early:
                outcomes['b482'] = 1
                start = advance(prefix, (q, {}, [True]), outcomes, ones, False)[0]
                assert start[1]['b482'] == 1
            outcomes.update(b535=late, b536=reset)
            old_state, old_sign, old_cost = advance(left, start, outcomes, ones, True)
            new_state, new_sign, new_cost = advance(right, start, outcomes, ones, True)
            assert old_state == new_state and not ((old_sign ^ new_sign) & active)
            assert old_cost - new_cost == early * late
            changes[early,late,reset] = old_cost - new_cost
            if (early,late,reset) == (1,1,0):
                removed = advance(negative, start, outcomes, ones, True)[1]
                exposed += ((old_sign ^ removed) & active).bit_count()
    return changes, exposed


# ---- end of Atakan Aldemir's code ----


def fuse_v4(rows):
    """Atakan Aldemir's V4 sign fusion on the Measure Early rows (33,419 lines), with his checks: 219 local words on
    the path, the published masks, every input and four outcome layouts replayed, and the negative control."""
    words = collect_words(rows)
    assert len(words) == 219
    certificate = fit_phase(words)
    assert certificate[2:4] == [2174, 772] and len(certificate[-1]) == 25
    fused = fuse_early(rows, certificate)
    gains, negative_control = replay_inverse(rows, fused)
    assert negative_control == 458753
    assert gains == {(1, 1, 0): 1, (1, 1, 1): 1, (1, 0, 0): 0, (0, 1, 1): 0}
    return fused


# Levels past V5, in order: Carry Paths V1 (v6), V2 (v7), V3 (v8), V4 (v9), Measure Early (v10), Three CZs (v11);
# 'v12' is Measure Early V4 (the sign fusion on v10, without Three CZs, as Atakan Aldemir ships it).
CHAIN = ('v6', 'v7', 'v8', 'v9', 'v10', 'v11', 'v12', 'v13')
# 'v13' is Measure Early V10's inverse (c821176a): Carry Paths V4 (v9, 2815380b) + his 62 byte edits of V5-V7
# (stage_measure_early_v10), -0.0109 Toffoli per shot below v12.


def carry_chain(km, v5_data, level, out):
    """Atakan Aldemir's carry edits on V5 (its KMB bytes) up to ``level``, as his notebooks apply them: V1 and V2 on
    the V5 text read back from its KMB, V3 and V4 on the V2 / V3 text in memory, Measure Early on the V4 text read
    back from its KMB. Every intermediate is written to ``out`` and must match its published hash."""
    stop = CHAIN.index(level)
    check_interface()
    rows = carry_paths(_lines(km, v5_data))
    if stop == 0:
        return _write(km, rows, out)
    steps = [(second_route, V7_SHA), (three_carries, V8_SHA), (direct_carry, V9_SHA)]
    for edit, want in steps[:stop]:
        rows = edit(rows)
        s, nq, n = _write(km, rows, out)
        if s != want:
            return s, nq, n
    if level in ('v10', 'v11', 'v12'):
        return measure_early_file(km, Path(out).read_bytes(), out, level)
    if level == 'v13' and s == V9_SHA:
        return measure_early_v10_file(out)
    return s, nq, n


def measure_early_v10_file(out):
    """Atakan Aldemir's Measure Early V10 inverse: his 62 byte edits on the Carry Paths V4 KMB at ``out``."""
    from stage_measure_early_v10 import cmd_invsqrt_v10
    r = cmd_invsqrt_v10({'src': str(out), 'out': str(out)})
    return r['sha256'], 36, None


def measure_early_file(km, v9_data, out, level='v10'):
    """Measure Early on Carry Paths V4 (its KMB bytes); with level 'v11' then Three CZs on the result read back, with
    'v12' Atakan Aldemir's V4 sign fusion on the Measure Early rows in memory (as his notebook does)."""
    rows = measure_early(_lines(km, v9_data))
    s, nq, n = _write(km, rows, out)
    if level == 'v11' and s == V10_SHA:
        s, nq, n = three_czs_file(km, Path(out).read_bytes(), out)
    elif level == 'v12' and s == V10_SHA:
        s, nq, n = _write(km, fuse_v4(rows), out)
    return s, nq, n


def three_czs_file(km, v10_data, out):
    return _write(km, three_czs(_lines(km, v10_data)), out)


def build(src, out, patch=True):
    """Write V12 (6e067667 head and tail around E1073's middle) to out, then with ``patch`` Atakan Aldemir's edits on
    it: 'v3' (or True for the old behaviour) the V3 sign move, 'v4' the V4 second route, 'v5' V4 plus the V5 kept
    carry, 'v6' to 'v11' V5 plus the CHAIN edits ('v10' ends at Measure Early 9b6fc658; 'v11', the default stage, adds
    Three CZs, 54879dd2). ``src`` may also be V12 (0ee2e5dc) or V5 (87e4377f) itself, as FAST mode attaches them, V4 of
    Carry Paths (2815380b, 'v10' / 'v11') or Measure Early (9b6fc658, 'v11' only). Return (sha256, qubits,
    instructions, V12 sha)."""
    import kickmix as km
    data = Path(src).read_bytes()
    sha_in = hashlib.sha256(data).hexdigest()
    level = 'v3' if patch is True else patch
    if sha_in == V10_SHA:
        if level not in ('v11', 'v12'):
            raise ValueError(f'a Measure Early input only takes the v11 / v12 edits, not {patch!r}')
        if level == 'v12':
            return (*_write(km, fuse_v4(_lines(km, data)), out), V12_SHA)
        return (*three_czs_file(km, data, out), V12_SHA)
    if sha_in == V9_SHA:
        if level not in ('v10', 'v11', 'v12', 'v13'):
            raise ValueError(f'a Carry Paths V4 input only takes the v10 - v13 edits, not {patch!r}')
        if level == 'v13':
            Path(out).write_bytes(data)
            return (*measure_early_v10_file(out), V12_SHA)
        return (*measure_early_file(km, data, out, level), V12_SHA)
    if sha_in == V5_SHA:
        if level not in CHAIN:
            raise ValueError(f'a V5 input only takes the {"/".join(CHAIN)} edits, not {patch!r}')
        return (*carry_chain(km, data, level, out), V12_SHA)
    if sha_in == V12_SHA:
        Path(out).write_bytes(data)
        s12, nq, n = V12_SHA, 36, None
    else:
        seq = _lines(km, data)
        mid = _lines(km, e1073_bytes())
        s12, nq, n = _write(km, make(seq, mid), out)
    if not patch or s12 != V12_SHA:
        return s12, nq, n, s12
    rows = _lines(km, Path(out).read_bytes())
    if level == 'v3':
        lines = sign_move(rows)
    elif level == 'v4':
        lines = route_v4(rows)
    elif level == 'v5' or level in CHAIN:
        lines = carry_v5(rows, route_v4(rows))
    else:
        raise ValueError(f'unknown patch level {patch!r}')
    s, nq, n = _write(km, lines, out)
    if level in CHAIN and s == V5_SHA:
        # Atakan reads V5 back from its kmb, so take the same round trip before the carry-path edits.
        s, nq, n = carry_chain(km, Path(out).read_bytes(), level, out)
    return s, nq, n, s12


PATCH_SHA = {'v3': PATCHED_SHA, 'v4': V4_SHA, 'v5': V5_SHA, 'v6': V6_SHA, 'v7': V7_SHA, 'v8': V8_SHA, 'v9': V9_SHA,
             'v10': V10_SHA, 'v11': V11_SHA, 'v12': V12F_SHA,
             'v13': 'c821176aab85ad06070ca202c02bc91e0e0747f5c20cdcd89730e6c2b361481e'}
# Inputs the stage accepts: the carry-reuse inverse it rebuilds V12 from, V12 itself, V5 (for the CHAIN edits),
# Carry Paths V4 (for Measure Early on) and Measure Early (for Three CZs alone).
INPUT_SHAS = (SOURCE_SHA, V12_SHA, V5_SHA, V9_SHA, V10_SHA)


def cmd_invsqrt_shared(a):
    src, out = Path(a['src']), Path(a['out'])
    sha_in = _sha(src)
    if sha_in not in INPUT_SHAS:
        raise ValueError(f'invsqrt_shared needs the carry-reuse inverse {SOURCE_SHA[:8]} (or V12 / V5 / V9 / V10), got {sha_in[:8]}')
    patch = a.get('patch', 'v13')
    patch = 'v3' if patch is True else patch
    s, nq, n, s12 = build(src, out, patch)
    want = PATCH_SHA[patch] if patch else V12_SHA
    res = dict(out=str(out), sha256=s, expected=want, match=(s == want), v12_match=(s12 == V12_SHA), num_qubits=nq,
               instructions=n, bytes=out.stat().st_size)
    if a.get('charge', True):
        from stage_invsqrt_parity import charge
        e = Path(out).with_name('e1073.kmb')
        e.write_bytes(e1073_bytes())
        res.update(charge_before=charge(src), charge_e1073=charge(e), charge_after=charge(out))
        res['toffoli_saved'] = res['charge_before'][0] - res['charge_after'][0]
        e.unlink()
    return res


# ---- Atakan Aldemir V12, code cell 28 (unchanged) ----
from itertools import combinations
class Span:
 def __init__(self): self.M={}; self.L=[]
 def reduce(self,v):
    k=0
    while v and (item:=self.M.get(v.bit_length())):
        v^=item[0];k^=item[1]
    return v,k
 def add(self,v,t):
    v,k=self.reduce(v)
    if v:
        self.M[v.bit_length()]=(v,k^(1<<len(self.L)));self.L.append(t)
 def sol(self,v):
    v,k=self.reduce(v)
    if v:return None
    out=[]
    while k:
        bit=k&-k;out.append(self.L[bit.bit_length()-1]);k^=bit
    return out
def rref(vec):
    p={}
    for n in vec:
        for k in sorted(p,reverse=True):
            if n & k:n^=p[k]
        if not n:continue
        k=1<<(n.bit_length()-1)
        for h,g in p.items():
            if g&k:p[h]^=n
        p[k]=n
    return tuple(p[k]for k in sorted(p))
def step(x):
    a=0
    while x:
        b=x&-x;x^=b;a^=b*2-1
    return a
def product(a,b):
    s=step(a)&step(b)
    return s^(s>>1)
# Mask is a sum over GF(2) of nested thresholds R1..R10

def qxor(x,y):return f'CX q{x} q{y}'
def cc(a,b,t):return f'CCX q{a} q{b} q{t}'
def comb(A,v):
    B=Span()
    for j,u in A.items():B.add(u,j)
    ans=B.sol(v)
    assert ans!=None,(A,v)
    return ans
def parity(A,v,t):
    assert t not in A
    return [qxor(j,t) for j in comb(A,v)]
def change(A,B):
    # Row-reduce two independent frames to the same canonical physical positions.
    def reduce_frame(H):
        z=dict(H);out=[]
        for i,v in enumerate(rref(H.values())):
            reg=22+i;w=comb(z,v)
            j=next(k for k in w if k>=reg)
            for t in w:
                if t!=j:out.append(qxor(t,j));z[j]^=z[t]
            if j!=reg:
                out.extend([qxor(j,reg),qxor(reg,j),qxor(j,reg)])
                z[j],z[reg]=z.get(reg,0),z[j]
                if not z[j]:del z[j]
        return out
    assert rref(A.values())==rref(B.values())
    return reduce_frame(A)+reduce_frame(B)[::-1]
def signal(A,v):
    B=Span()
    for j,h in A.items():B.add(h,f'Z q{j}')
    for (j,a),(k,b) in combinations(A.items(),2):B.add(product(a,b),f'CZ q{j} q{k}')
    r=B.sol(v)
    assert r!=None,(A,v)
    return r
def form(A,a,b,j):
    assert not ({j,34,35}&A.keys())
    x=parity(A,a,34)+parity(A,b,35)
    return x+[cc(34,35,j)]+x[::-1]
def squeeze(o):
    while True:
        p=compress(o)
        if p==o:return o
        o=p
initial={22:512,23:256,24:64,25:4,26:128,27:32,28:16,29:8,32:2}
def sign1(i,t):
    a=2*i;b=a+1
    return [f'X q{a}',f'X q{b}',f'CCZ q{t} q{a} q{b}',f'X q{b}',f'X q{a}']
def cond(m,ops):return [f'PUSH_CONDITION if b{m}']+ops+['POP_CONDITION']
R={24:512,25:34,26:4,27:136,28:16,29:64,30:256}
def start19(seq):
    A={22:1022,23:340,24:546,29:4};o=[]
    for j,(a,b) in enumerate([(136,336),(84,546),(256,528)],25):
        o+=form(A,a,b,j);A[j]=product(a,b)
    o+=change(A,R)
    for bit,v in [(6,8),(3,258^4^288^product(258,4))]:
        o+=[s+f' if b{bit}' for s in signal(R,v)]
    o+=seq[32829:32955]
    return o
def fold(U):
    q=U[0]
    return [qxor(x,q) for x in U[1:]]
def gate(C,V,U,op='CCX'):
    # Apply U (C.V) to a disjoint control and a data parity V orthogonal to U.
    assert not set(C)&(set(V)|set(U)) and len(set(V)&set(U))%2==0
    q=U[0];h=[qxor(q,z)for z in U[1:]]
    V=[x for x in V if x!=q]
    w=h+fold(C)+fold(V)
    return w+[cc(C[0],V[0],q)]+w[::-1]
def mix(forward,side,pack):
    terms=[(340, 3, 5), (682, 2, 4), (1022, 4, 5), (1022, 2, 3), (784, 6, 9), (494, 6, 10), (324, 7, 9), (958, 7, 8), (596, 6, 8), (170, 7, 10), (766, 9, 10)];idx,spec,extend,entries=pack
    y,z,a,i,j,k,_=spec;assert (y,z,a)==(1,3,1)
    word,t,cut,Tinfo=extend;assert cut==0 and Tinfo==[1,11,14]
    A=initial if forward else R
    temp=[30,31,33,34,35]if forward else [22,23,31,32,33,34,35]
    assert len(entries)<=len(temp)
    data=[2*h+side for h in range(10)]
    old=entries
    def ctr(v):return sorted(comb(A,v))
    acts=[]
    for h,(v,p,q) in enumerate(terms):
        if forward and (v.bit_count()^(word>>h))&1:v^=2
        U=([p,q] if q!=10 else [p])
        V=([p,q] if q!=10 else [x for x in range(6,10) if x!=p])
        C=ctr(v)
        outs=[data[x]for x in U]+[temp[l] for l,(m,r) in enumerate(entries)if m>>h&1]
        acts.append(gate(C,[data[x]for x in V],outs))
    o=sum(acts[::-1] if forward else acts,[])
    def agg(val):
        L=[data[j+2]for j in range(8) if val>>j&1]
        if val>>8:L+=[temp[r]for r in sorted(comb({t:m for t,(m,w)in enumerate(entries)},val>>8))]
        return L
    v1,v2,v3,vy,vz,vt=map(agg,idx)
    u,v=data[:2]
    if forward:
        i^=(t&1)*2;j^=(t&2);k^=((t>>2)&1)*2
    h2=gate(ctr(j),[u,v]+v2,[u,v])
    fixY=[qxor(q,m)for q in vy for m in [u,v]]
    h3=gate(ctr(k),[u]+v3,[v])
    fixZ=[qxor(q,v)for q in vz]
    rest=h2+fixY+h3+fixZ
    h1=gate(ctr(i),[v]+v1,[u])
    T=[]
    if side:
        acc=[qxor(h,v) for h in vt]+([f'X q{v}']if forward else [qxor(26,v)])
        T=acc+[f'Z_POW q{v} 0.25']+acc[::-1]
    o+=(rest[::-1]+h1+T if forward else T+h1+rest)
    # Restore the aggregates in reverse order of the linear closure proof.
    flagw=[2<<h for h in range(9)] if forward else [4, 16, 34, 64, 136, 256]+[512]
    for l in reversed(range(len(entries))):
        mask,gs=entries[l];b=1101+side*8+l+(16 if forward else 0)
        o.append(f'HMR q{temp[l]} b{b}')
        for a,x in gs:
            target=(data+temp)[x];assert target not in temp[l:]
            if a==-1:o+=[f'Z q{target} if b{b}']
            else:o+=[f'CZ q{c} q{target} if b{b}'for c in ctr(flagw[a])]
    return o
def ladder(m,h,a,b):
    # m is the top bit pair index from which the missing threshold is computed
    x,y=2*m,2*m+1
    mid=[f'X q{x}',f'X q{y}',cc(h,x,32),cc(32,y,33),f'Z q33 if b{a}']
    mid+=sign1(m-1,33)+['HMR q33 b1131',f'CZ q32 q{y} if b1131','HMR q32 b1132',f'CZ q{h} q{x} if b1132',f'X q{y}',f'X q{x}']
    return cond(b,mid)+[f'BIT_INVERT b{b}']+cond(b,cond(a,sign1(m,h)))+[f'BIT_INVERT b{b}']
def tail19(seq):
    o=['HMR q25 b994']+cond(994,sign1(2,26))+['HMR q26 b995']
    yes=[cc(28,27,26),qxor(28,26),qxor(26,27)]+sign1(3,26)+['HMR q26 b996']+cond(996,sign1(4,28))
    no=['HMR q27 b996']+cond(996,sign1(4,28))
    o+=cond(995,yes)+['BIT_INVERT b995']+cond(995,no)+['BIT_INVERT b995']
    o+=['HMR q28 b997']+ladder(6,29,994,997)
    o+=['HMR q29 b998']+cond(995,cond(998,sign1(7,27))+['HMR q27 b999']+cond(999,sign1(8,30)))
    o+=['BIT_INVERT b995']+cond(995,ladder(8,30,996,998))+['BIT_INVERT b995']
    o+=['HMR q30 b1000']+cond(1000,sign1(9,24))+seq[33850:]
    return o

# Selected XOR combinations and their measurement corrections.
def prepare(sol=0):
    return (([386752, 90309, 390336, 263680, 4608, 4608], [1, 3, 1, 732, 256, 886, 107294790033204928], [554, 0, 0, [1, 11, 14]], [[128, [[0, 1], [1, 1], [1, 2], [2, 1], [2, 2], [2, 4], [3, 1], [3, 2], [3, 4], [4, 0], [4, 2], [4, 3], [4, 5], [5, 0], [5, 3], [6, 0], [6, 1], [6, 2], [6, 3], [6, 6], [6, 7], [7, 1], [7, 2], [7, 6], [7, 7], [8, 7], [8, 8]]], [18, [[2, 2], [2, 4], [3, 0], [3, 3], [3, 4], [4, 2], [4, 4], [6, 2], [6, 4], [7, 6], [7, 9], [8, 2], [8, 4], [8, 6], [8, 9]]], [352, [[0, 0], [1, 1], [2, 1], [2, 2], [2, 4], [3, 0], [3, 3], [4, 0], [4, 2], [4, 4], [5, 0], [5, 1], [5, 2], [5, 3], [5, 7], [6, 0], [6, 1], [6, 2], [6, 3], [6, 6], [6, 7], [7, 1], [7, 2], [8, 7], [8, 9]]], [1030, [[0, 1], [1, 0], [1, 1], [2, 2], [2, 4], [3, 1], [3, 3], [4, 2], [4, 4], [5, 0], [5, 2], [5, 3], [5, 7], [6, 2], [6, 3], [6, 6], [6, 7], [7, 1], [7, 5], [7, 9], [8, 4], [8, 5], [8, 7], [8, 8], [8, 9]]]]), ([14016, 310469, 9408, 263680, 4608, 4608], [1, 3, 1, 732, 256, 886, 107294790033204928], [554, 0, 0, [1, 11, 14]], [[8, [[0, 0], [0, 1], [1, 2], [1, 3], [2, 2], [2, 3], [3, 2], [3, 3], [4, 2], [4, 3], [5, 2], [5, 3], [6, 2], [6, 3]]], [1030, [[0, 0], [0, 2], [1, 0], [1, 3], [1, 4], [2, 1], [2, 5], [3, 1], [3, 2], [3, 5], [3, 8], [4, 0], [4, 1], [4, 2], [4, 3], [4, 4], [4, 5], [4, 6], [4, 8], [5, 2], [5, 3], [6, 3], [6, 4], [6, 6], [6, 7], [6, 8]]], [132, [[0, 1], [0, 2], [1, 3], [3, 0], [3, 1], [3, 3], [3, 5], [4, 1], [4, 3], [4, 4], [4, 5], [4, 6], [4, 8], [5, 4], [5, 5], [5, 6], [5, 7], [6, 4], [6, 5], [6, 6], [6, 7], [0, 10], [1, 10], [0, 11], [1, 11]]], [18, [[0, 0], [0, 1], [1, 1], [1, 2], [1, 3], [2, 3], [2, 5], [4, 2], [4, 4], [5, 0], [5, 2], [5, 3], [5, 5], [5, 7], [6, 3], [6, 5], [6, 6], [6, 7], [6, 9], [0, 10], [0, 11], [1, 11], [1, 12]]], [36, [[0, 2], [2, 1], [2, 2], [2, 5], [3, 1], [3, 2], [3, 5], [4, 0], [4, 5], [4, 6], [4, 8], [5, 0], [5, 5], [5, 6], [5, 8], [6, 4], [6, 5], [0, 10], [0, 11], [1, 11], [1, 13]]]]))
def make(seq,mid):
    fw,rev=prepare()
    front=seq[:216]+sum((mix(True,side,fw)for side in (0,1)),[])+seq[501:649]
    back=start19(seq)+sum((mix(False,side,rev)for side in (0,1)),[])+seq[33126:33236]
    assert len(seq)==33854 and len(mid)==33757
    assert seq[:649]==mid[:649] and seq[32762:]==mid[32665:]
    return squeeze(front+mid[649:32665]+back+tail19(seq))

def compress(seq):
    # Cancel two identical X/CX operations only when neither operand was
    # touched between them. Never cross a branch boundary or a measurement.
    o=[];last={}
    for row in seq:
        op,*args=row.split()
        if op not in ('CX','X','CCX','CSWAP','SWAP','Z','CZ','CCZ'):
            last.clear()
        else:
            wires=[w for w in args if w.startswith('q')]
            j=last.get(wires[0])
            if op in ('CX','X') and j is not None and o[j]==row and all(last.get(w)==j for w in wires):
                o[j]=None
                for w in wires:last.pop(w,None)
                continue
            for w in wires:last[w]=len(o)
        o.append(row)
    return [s for s in o if s is not None]
def early(seq):
    assert seq[21642:21646]==['PUSH_CONDITION if b666','CX q13 q27','X q27','HMR q27 b681']
    assert not any('b1035' in line for line in seq)
    assert seq[21761:21763]==['HMR q35 b660','PUSH_CONDITION if b660']
    assert seq[21783]=='POP_CONDITION'
    # b1035 := b86 XOR b681. Leave the unequal case exactly as it was.
    match=[]
    for m in (86,681):
        match.extend([f'PUSH_CONDITION if b{m}','BIT_INVERT b1035','POP_CONDITION'])
    same=match+['PUSH_CONDITION if b1035']+seq[21664:21783]+['POP_CONDITION','BIT_INVERT b1035','PUSH_CONDITION if b1035']
    # q27 still contains c1. The released last scratch q25 holds c3.
    third=lambda part:[s.replace('q27','q25') for s in part]
    same+=third(seq[21671:21707])
    # (a XOR c)(b XOR c) XOR c = maj(a,b,c). Restore controls and fold directly into q4.
    same+=seq[21707:21711]+['CZ q11 q3 if b85','Z q32 if b85',
                           'CCX q11 q3 q4']+seq[21712:21714]+['CX q32 q4','CX q12 q4']
    same+=third(seq[21733:21761])
    # Clean c2 and c1 by their own measurements. No recomputed majority.
    same+=['CX q27 q35','HMR q35 b660','CX q6 q30','CX q27 q6',
           'CZ q6 q30 if b660','CX q27 q6','CX q6 q30']
    same+=[s.replace('b654','b661') for s in seq[21664:21671]]
    same+=['POP_CONDITION']
    return seq[:21664]+same+seq[21783:]

