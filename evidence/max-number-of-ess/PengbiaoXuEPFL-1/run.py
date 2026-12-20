"""Exact classification of an entrywise box of 17-strategy partnership games."""
from collections import Counter
from itertools import combinations_with_replacement
from math import factorial, prod
import json

N = 17
A = (
    (-304962323, -2932342, -203142086, 164440805, 426885332, 306836707, 164440805, 426885332, 306836707, 148908362, 427131888, 313943959, 423551981, 285829486, 387537130, 278662247, 155366968),
    (-2932342, -202070283, -127288436, 426885332, 191464505, 339661972, 426885332, 191464505, 339661972, 424328792, 184421506, 347721108, 145645521, 309919534, 310659336, 178454464, 461081821),
    (-203142086, -127288436, -287771380, 306836707, 339661972, 266244094, 306836707, 339661972, 266244094, 305414484, 340958471, 288604211, 337758849, 301518480, 135323620, 425286294, 372157774),
    (164440805, 426885332, 306836707, -304962323, -2932342, -203142086, 164440805, 426885332, 306836707, 148908362, 427131888, 313943959, 423551981, 285829486, 387537130, 278662247, 155366968),
    (426885332, 191464505, 339661972, -2932342, -202070283, -127288436, 426885332, 191464505, 339661972, 424328792, 184421506, 347721108, 145645521, 309919534, 310659336, 178454464, 461081821),
    (306836707, 339661972, 266244094, -203142086, -127288436, -287771380, 306836707, 339661972, 266244094, 305414484, 340958471, 288604211, 337758849, 301518480, 135323620, 425286294, 372157774),
    (164440805, 426885332, 306836707, 164440805, 426885332, 306836707, -304962323, -2932342, -203142086, 148908362, 427131888, 313943959, 423551981, 285829486, 387537130, 278662247, 155366968),
    (426885332, 191464505, 339661972, 426885332, 191464505, 339661972, -2932342, -202070283, -127288436, 424328792, 184421506, 347721108, 145645521, 309919534, 310659336, 178454464, 461081821),
    (306836707, 339661972, 266244094, 306836707, 339661972, 266244094, -203142086, -127288436, -287771380, 305414484, 340958471, 288604211, 337758849, 301518480, 135323620, 425286294, 372157774),
    (148908362, 424328792, 305414484, 148908362, 424328792, 305414484, 148908362, 424328792, 305414484, -302329886, 17854374, -197821761, 470204890, 288441814, 378933499, 251978956, 175959465),
    (427131888, 184421506, 340958471, 427131888, 184421506, 340958471, 427131888, 184421506, 340958471, 17854374, -203186543, -127962446, 176756083, 309231439, 284908520, 157411428, 489012399),
    (313943959, 347721108, 288604211, 313943959, 347721108, 288604211, 313943959, 347721108, 288604211, -197821761, -127962446, -288930617, 363720115, 282882776, 108194090, 377216921, 366697475),
    (423551981, 145645521, 337758849, 423551981, 145645521, 337758849, 423551981, 145645521, 337758849, 470204890, 176756083, 363720115, -91631194, 71869786, 104240994, 30402836, 105562838),
    (285829486, 309919534, 301518480, 285829486, 309919534, 301518480, 285829486, 309919534, 301518480, 288441814, 309231439, 282882776, 71869786, 23291825, -2607928, 176620477, -94093508),
    (387537130, 310659336, 135323620, 387537130, 310659336, 135323620, 387537130, 310659336, 135323620, 378933499, 284908520, 108194090, 104240994, -2607928, -689936012, 689936012, 122529232),
    (278662247, 178454464, 425286294, 278662247, 178454464, 425286294, 278662247, 178454464, 425286294, 251978956, 157411428, 377216921, 30402836, 176620477, 689936012, -273122693, 35314195),
    (155366968, 461081821, 372157774, 155366968, 461081821, 372157774, 155366968, 461081821, 372157774, 175959465, 489012399, 366697475, 105562838, -94093508, 122529232, 35314195, -488428891),
)

# One sorted mask per orbit under permutations of the first three triples.
SUPPORTS = (
    4963, 5027, 5036, 5985, 6049, 6489, 6553, 6569, 6937, 7073, 7497, 7561,
    7945, 9050, 9114, 9130, 9561, 9625, 9641, 10065, 10129, 10961, 11153, 11473,
    11601, 13082, 13154, 13593, 13665, 14097, 14545, 14673, 15121, 15625, 21201, 21273,
    21329, 21409, 21705, 21833, 22153, 22281, 22729, 22921, 23177, 25298, 25426, 25809,
    25937, 26257, 27281, 29329, 29457, 29833, 29961, 30857, 37667, 37732, 38689, 39193,
    39265, 39713, 40201, 41754, 41890, 42265, 42275, 42340, 42401, 42769, 42786, 42788,
    43217, 43290, 43299, 43362, 43409, 43428, 43810, 44305, 44324, 45858, 45860, 46369,
    47377, 47393, 47396, 49873, 49946, 49955, 50018, 50065, 50084, 50377, 50457, 50529,
    50569, 50825, 50961, 50977, 50980, 51409, 51481, 51491, 51537, 51556, 51617, 51985,
    52004, 52361, 52513, 54033, 54052, 54537, 55433, 55585, 58001, 58146, 58505, 58657,
    59665, 59684, 66915, 66979, 66988, 67426, 67490, 67930, 67994, 68010, 68378, 68514,
    68890, 68962, 70498, 70562, 71009, 71073, 72017, 72081, 72465, 72969, 72977, 74522,
    74658, 75033, 75169, 75537, 75985, 76177, 77073, 82642, 82834, 83153, 83226, 83298,
    83345, 83601, 83730, 84178, 84306, 84754, 85137, 86673, 86801, 86802, 87177, 87305,
    87313, 88201, 88209, 90898, 91409, 92305, 99619, 99748, 100130, 100634, 100770, 101666,
    103202, 103204, 103713, 103716, 104721, 104737, 104738, 104740, 107812, 108834, 115345, 115474,
    115490, 115849, 115985, 116001, 116004, 116881, 117009, 117026, 117028,
)


def require(test):
    if not test:
        raise ArithmeticError("certificate rejected")


def exact(a, b):
    q, r = divmod(a, b)
    require(b > 0 and r == 0)
    return q


def dot(u, v):
    require(len(u) == len(v))
    return sum(a*b for a, b in zip(u, v))


def absolute_sum(v):
    return sum(map(abs, v))


def classify(S):
    """Return class and a safe strict threshold as an integer pair."""
    base = S[0]
    # On the current prefix, x = z/d and P = H/d in the README.
    d = 1
    z = [1]
    H = [[0]]
    for r, j in enumerate(S[1:], 1):
        # Append index j to the prefix. w/d is its A-orthogonalized direction.
        b = [A[j][i] - A[base][i] for i in S[:r]]
        w = [dot(row, b) for row in H]
        w[0] -= d
        w.append(d)
        b_new = b + [A[j][j] - A[base][j]]
        d_new = -dot(w, b_new)
        if d_new <= 0:
            require(sum(w) == 0)
            return 'curvature', -d*d_new, absolute_sum(w)**2

        # A positive leading principal minor. Update the stationary point
        # and the lifted inverse using the Schur complement.
        t = dot(z, b)
        z = [exact(d_new*u + t*v, d) for u, v in zip(z+[0], w)]
        H = [[exact(d_new*H[i][k] + w[i]*w[k], d) for k in range(r)]
             + [w[i]] for i in range(r)]
        H.append(w)
        d = d_new

    require(sum(z) == d)
    margins = []
    for x, row in zip(z, H):
        if x <= 0:
            return 'outside face', -x, absolute_sum(row)
        margins.append((x, absolute_sum(row)))

    values = [dot([A[j][i] for i in S], z) for j in range(N)]
    require(all(values[i] == values[base] for i in S))
    for j in range(N):
        if j in S:
            continue
        gap = values[base] - values[j]
        b = [A[base][i] - A[j][i] for i in S]
        v = [dot(row, b) for row in H]
        v[0] += d
        # Include the outside j coefficient, which equals -d.
        norm = d + absolute_sum(v)
        if gap <= 0:
            return 'outside step', -gap, norm
        margins.append((gap, norm))

    # Test active mass margins and all outside gaps, with their own norms.
    require(all(10*a > 19*b for a, b in margins))
    require(10*d > 19*sum(absolute_sum(row) for row in H))
    best = None
    for a, b in margins:
        if b and (best is None or a*best[1] < b*best[0]):
            best = (a, b)
    require(best is not None)
    return 'ESS', best[0], best[1]


def representatives():
    """Each representative has sorted three-bit column masks."""
    for triple in combinations_with_replacement(range(8), 3):
        w = 6 // prod(factorial(m) for m in Counter(triple).values())
        low = sum(u << (3*k) for k, u in enumerate(triple))
        for tail in range(1 << (N-9)):
            mask = low | (tail << 9)
            if mask:
                yield mask, w


def main():
    require(len(A) == N and all(len(row) == N for row in A))
    require(all(type(x) is int for row in A for x in row))
    require(all(A[i][j] == A[j][i] for i in range(N) for j in range(N)))
    # These two swaps generate S_3. They preserve the whole perturbation box.
    for k in (0, 3):
        p = list(range(N))
        p[k:k+6] = p[k+3:k+6] + p[k:k+3]
        require(all(A[i][j] == A[p[i]][p[j]] for i in range(N) for j in range(N)))

    counts = Counter()
    minima = {}
    seen = []
    examined = 0
    for mask, w in representatives():
        S = [i for i in range(N) if (mask >> i) & 1]
        status, a, b = classify(S)
        require(b > 0 and 10*a > 19*b)
        if status not in minima or a*minima[status][1] < minima[status][0]*b:
            minima[status] = (a, b, mask)
        if status == 'ESS':
            require(len(S) == 7)
            seen.append(mask)
        counts[status] += w
        examined += 1

    require(examined == 30719 and sum(counts.values()) == (1 << N)-1)
    require(tuple(sorted(seen)) == SUPPORTS and len(seen) == 201)
    require(counts == {'curvature': 95796, 'outside face': 27691,
                       'outside step': 6697, 'ESS': 887})
    for status in sorted(counts):
        a, b, mask = minima[status]
        q, r = divmod(10**6*a // b, 10**6)
        print(status, counts[status], 'minimum threshold rounded down',
              f'{q}.{r:06d}', 'mask', mask)
    count = counts['ESS']
    print(json.dumps({'interval': [str(count), str(count)]}))


if __name__ == '__main__':
    main()
