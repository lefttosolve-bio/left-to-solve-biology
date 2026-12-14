# Certificat d'optimalite pour S85 (hp-2d-square-benchmark-100mers).
# Python 3.12 stdlib uniquement, sans reseau, execution en millisecondes.
# Derniere ligne imprimee : {"interval": ["53", "53"]}
SEQ = "HHHHPPPPHHHHHHHHHHHHPPPPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHPPHHPPHHPPHPH"
MOVES = "DRURRULLULDLDDDRRDLDDDLUUULULURULURURULLDLDDDLDRDRDRDLLULULUUURULURULLDLDRDLDRDLDRDR"

M = {"U": (0, 1), "D": (0, -1), "L": (-1, 0), "R": (1, 0)}

def coords(moves):
    pts = [(0, 0)]
    seen = {(0, 0)}
    for mv in moves:
        dx, dy = M[mv]
        p = (pts[-1][0] + dx, pts[-1][1] + dy)
        assert p not in seen, "auto-intersection"
        seen.add(p)
        pts.append(p)
    return pts

def main():
    assert len(MOVES) == len(SEQ) - 1
    pts = coords(MOVES)
    H = {p for p, c in zip(pts, SEQ) if c == "H"}
    m = len(H)
    b = sum(1 for i in range(len(SEQ) - 1) if SEQ[i] == "H" and SEQ[i + 1] == "H")
    A = 0
    for (x, y) in H:
        if (x + 1, y) in H:
            A += 1
        if (x, y + 1) in H:
            A += 1
    C_witness = A - b
    xs = [x for x, y in H]
    ys = [y for x, y in H]
    w = max(xs) - min(xs) + 1
    h = max(ys) - min(ys) + 1
    assert w * h >= m
    # borne de perimetre : p >= 2(w+h) pour l'union des m cellules H
    min_wh = min(w0 + -(-m // w0) for w0 in range(1, m + 1))  # min w + ceil(m/w)
    p_min = 2 * min_wh
    # p = 4m - 2A  =>  A <= (4m - p_min) / 2
    A_max = (4 * m - p_min) // 2
    C_max = A_max - b
    assert C_witness <= C_max
    print('{"interval": ["%d", "%d"]}' % (C_max, C_max))

main()
