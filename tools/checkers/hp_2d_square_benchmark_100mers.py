"""Trusted checker for hp-2d-square-benchmark-100mers (tools/biology_verify.py): re-derives the number of H-H contacts
of a fold of one of the three benchmark sequences, from the moves alone.

object.json: {"sequence": "S100a" | "S100b" | "S85", "moves": "URDL..."}
  n - 1 moves in U, D, L, R from the first residue at (0, 0); the walk must be self-avoiding. Contacts: pairs (i, j)
  with j >= i + 2, both H, at lattice distance 1. The sequences are the problem page's, expanded.
Cell: the sequence name; value: the number of contacts (energy E = -contacts).
"""

OBJECT = '{"sequence": "S100a" or "S100b" or "S85", "moves": "n-1 letters U D L R"}'
SEQ = {
    "S100a": "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH",
    "S100b": "PPPHHPPHHHHPPHHHPHHPHHPHHHHPPPPPPPPHHHHHHPPHHHHHHPPPPPPPPPHPHHPHHHHHHHHHHHPPHHHPHHPHPPHPHHHPPPPPPHHH",
    "S85": "HHHHPPPPHHHHHHHHHHHHPPPPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHPPHHPPHHPPHPH",
}
STEP = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}


SIDE = "lower"   # the object shows the quantity is at least its value


class Refused(Exception):
    pass


def derive(o):
    if not isinstance(o, dict) or set(o) != {"sequence", "moves"}:
        raise Refused("expected exactly the keys sequence, moves")
    name = o["sequence"]
    if name not in SEQ:
        raise Refused('"sequence" must be "S100a", "S100b" or "S85"')
    s, moves = SEQ[name], o["moves"]
    if not isinstance(moves, str) or len(moves) != len(s) - 1 or set(moves) - set(STEP):
        raise Refused(f'"moves" must be {len(s) - 1} letters among U, D, L, R')
    pos, x, y = [(0, 0)], 0, 0
    for m in moves:
        dx, dy = STEP[m]
        x, y = x + dx, y + dy
        pos.append((x, y))
    at = {}
    for i, p in enumerate(pos):
        if p in at:
            raise Refused(f"the walk is not self-avoiding: residues {at[p] + 1} and {i + 1} both sit at {p}")
        at[p] = i
    c = 0
    for i, (px, py) in enumerate(pos):
        if s[i] != "H":
            continue
        for q in ((px + 1, py), (px, py + 1)):   # each lattice edge once
            j = at.get(q)
            if j is not None and abs(i - j) >= 2 and s[j] == "H":
                c += 1
    return name, c
