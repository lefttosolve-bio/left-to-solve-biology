# SPDX-License-Identifier: Apache-2.0
# Exact (w,k)=(3,13) forward sampling. brownjasonlee and OpenAI Codex.
# See README.md for the construction, verification and related work.
import base64
from fractions import Fraction
from itertools import product
import json

import numpy as np

if not __debug__:
    raise RuntimeError("run with assertions enabled")

CAP = (1 << 15) - 1
# Five offsets per byte, least significant trit first.
PACKED = (
    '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'
    '8vLuGlDYCAAAAAAY8tga8AAbeQFReXl5eeV5eXl5BPAAG14BouQITscOAHh55Hl5eXl5eXl5eXl2DVpweXmdeayGeXB5eXl5eXl5'
    'eXl5eXl5eXkBdnleeXl5eXl5eXl5dnl5ecrmeeV5ecp6KGx5eXZ5nXOheZ15eXl5eXl5eXl5eXl5eXl5hXl5eXl55X15eXl5AVF5'
    'eXl5eXl5eXkEAAAAAQAAbAAAWwxaeCh4eXl5eXl5eXl5eVoDAHgoAJl5UW15H3nlDXh5eXmF8oZ9eXkN6gJTeF4z8vLwcc6GeXkA'
    'bHl5eXl5eXl5eXAoHnV5adt5eX15eXnO8vJ6eW/u8vLy8VBQ2AAAJAwAGPLsWfCkhnlweXl5ecp6eXl5eXl5onp5cHbl8oZ2eXnx'
    '8vKh8vLy8vLy7PLy8vLy1/Lg8vLy8vLy8uby8nl5efHy8n2FzvLy4FDkCLrO8vLy4PII8ABseQGm8vLy6VDwAgAAAAAAAOoCCBsB'
    'AHYNAHh5eXmFqoZ5KCgbAQB5DQCEUNh9eVnl8j6h5Qjw8vLy1/LyCPAAAAAAovLy8vLy8oYs2HV5eeXy8qHlefGiGkhvKACZhfI1'
    'nQd9eXmFeXl5haHlfXl5DXUBWXhVH/JQ6np5b3Z5eXl5eXnleXl5eXl5KBt5eXZ5eXl5eXl58vLyenl57vLy8u7y8vLy8s7y8vLy'
    '8qHx8oZ5eXl5eXl5eXl5eXl5ec56eXB5eXmFeXl5HygAdXlb5PLyoXnu8gAAABsAABLwogh2AV55Xm95eXl5eXl5eXYNdgFReQQA'
    'eQ1IeHlv7vKkhnl5yvLy8srm8gJQAFHxotjy8vLy8vJ5DQB4eXmdecp6eXko5AgYeQ1ahPLyfXlVDZoBUXkEAK9E7HrK2wQAAAAA'
    'AADYAABaDAB4KGx5eXl5eXl5eXl5Wg0AbygAdXkAG3kfyvLy8nkNmfDy8qHx8lDrAgDbBITyUOqG8tp9ee56eXl55fLyeXmdAVAA'
    'WnlabO4+oXhe8AADAAAAAAAAAGxRAAAAAAAAAAAAAAAAAAAAAAFReQRRJAEAGyUAAAAAAAAAAAAAAFEDAAABAFEbANjy8vLdCBgA'
    'AAAAAAAA8KICJAIAeAQAeQ0AeChseXlaDZkAAAAAAMYOG2woAHV5eXl5eXl5eXl55XkBCQBRAQAAdQEAeAQAeXl5eXl5eXl5eXl5'
    'eXkEAHkodnl55Hl5eXl5H3l5eXnOep15eeVe8QBseXDK5hqEeXl2eXl5eXl5eXl5eXl5eXYNAHh5b3l5rXp5KCgAAQB1DQAnKBt5'
    'eVEAAAAAAAAAAAAAAAAAdXkAbHlweXleeXkoeQEAAFEAAABaAAAeBACiGgB4eW+dhch6eQcNAAAAAAAAAFBsBDMAbHkBUXleecop'
    'eXl5eVV4ABt5AaLkBBh2DSQzUNhieVHl8vLy7/LwogUAAAAASPCkGusCUXleeHl5eXl5eXl5eSh5AVp4VR7KRJp5eXju8vLy8fLy'
    '8vLy6fLy8lDYvPK88vLy8vLy8s7y8np5ee7y8oadhfLyCPCsAhKE8vKhhaQaAAAAAAAA8lDyGvLYCAAAAAAAANgIAwAAAGwkAHV5'
    'Wyh5AVF4BAAAAAAAAAAA8AAAdgGi8hrwogJI8vLy8vLyGuoCAAAAAPLy8vLy4KHlAGx5HKby8vLO5usCUAAAAADY6gKh2Ae6eXl2'
    'eXl5nfHyhp15KAAAAAkDAAAUAABvAGx5eXl5eXl5eXl5eXl5eQBseRx5eXl5eXl28fLyfXl55fLy8uby8rYaAG992+7y8obu8qF5'
    'eXl5eXl5znp5eXl5eXN5eV55ynrOenl5VRsAbHkcx/Ly8vLy8gIAAAAAAADqAgAAAAB5DQB4eXh5eXZ5eXAoAAEACQAAACwAWnkA'
    '2PICa3l5efLy8oby8gjwAAAAAKLy8vKqUOp6KAB1eXnleXl5eXl5WhkAHg0AmYXyNXkBr+QI8HkoW/Hy8qHx6RoSAAAAAAC8UOrD'
    '6dh1ecaDeXl55X3WeXl5HygAWnkAeO4Ca3leePLy8oNQ8PLy8vLy8vLyqrzy8vHy8vLy8vLy7vKheZSF8vLyg87m8vKiG4IBx/Ly'
    '8s7m8AIJAFEcANjsUKF5BG8AAAAAAAAATgAAAAAA2AAAeQ12bREAdYVaAgAAAAAAAFEAABsoAEjyohpSAKLy8vLy8vICUAAAAADY'
    '8vLy7FDwxw4AeCh4nfLs8p2FUNgIAAAAAAZQ2GKBAGx5H315eXnKhu56eXkEbAAbXhys8rzweQ3renl5eXl5eXl5eXl5eXkNUXl5'
    'eHl5fXl5ecrmCPB5eXnx8vKh1vLy7gKheXl48vLyes5ueXl5eXl5yuby8nl5eXks2Hl5duWd8aF5eXlbDQB4KBt5hcp6eW0oAAAA'
    'AAAAABoAUXgAbHkBUXl5eXkoeXl5eQQeAAB5AQB4BAB5KFuE8th3eXnl8vLy5vLyohoSbAoA6vKiGupQoXkEAHl5eYXy5n15eQ3u'
    'AlF5BBvOGup6eXju8vLy7gHp8vLy8vLy2lA8a/C24Ozy8vC88M1NoHp5ep3x8tedhSwbAajNDgCf8vJr1uny8vLy8vLy8vLy1/Ly'
    '8vLy8vJQ8vLy8vLy7PLy8n15zfLy8vLmofLy8vLX8uBQ8vLyUPLy8LzwzUQI8PLyofLgGgAAAAAAANoa6t6kADbxAGx51uDv8vDO'
    '6U4CUDZaggDY8Kpr203w8vLy8lDy8vLy8vLy8tqqPPK2GvLy8vLy8vLyPrzmBPDy8vKG8u8a8qQa6wCi8vLy8vLqhs7yfXl55fLy'
    'oeag8rQatIZQNuzy8lDu8qF5eXl5eXl5fXl5eXl5eQF1eV55zubuesrm7vLyhtOF8vLy8uny8vLy8qHy8vLy8vLy8vLK5p15eXmd'
    '8fKGeXl55PLyeSh88fLyoYXpTesCUXgEbPLy8tfy8ggAAAAAAKLYvPLYO0h6KAB1eXbl7oaheV6CUQMAbygAmfGiI3kcrPLy8Hl5'
    'efHy8qHy8vLyPvLpUD7y8vLy8vKh8QBseXDK8vLyeeWdAVA2WnkA2PLy8uZN8qIFAAAAAOrwttedIj4AAAAAAAAACAAAbABseQF5'
    'eV55xzJMeHl5BHgAACQBUeUEAHUNW/Hy8qHxovLy8vLs8vK8GgA88urw8vLy8fKh5vHyeSiU8fLymIXOUPICABsAAM7y8obp3ggb'
    'AAAAAADYAAABDAAAAAAAAAAAJAAAAAAAAAAAHhsAAxgAAFsBAQAAAAAAAAAJAABsAADqAgAAAADy8vLy8vIIBgAAAACi8gjwoxQA'
    'GwYAWl4AbO4CWnlVDKIaAAAAAABXURxRAFF4BAB5eXnW8t59eX0NAAAAAwAAogUAbA0AdXl5eXl5eXl5eXl5eXkoAHV5Wnh5hX15'
    'eXnOGkh6eXnu8vLynfJQ2AgAWgwA8FDYYoVRbnltfXl5ec7y8np5eV7VAGx5HMbmGfBbQ5EACQBabQDYmQJTeQQAAAAAGwAAABgA'
    'AAAAUXkEAHkoeXl5eHl5dg0AAAAAAABRAwAACQAA8KJ0eQHK8vLyzu/yAgAAAAAANuoCUNgHAHkNAHgob53xyIZ5eSjYCAABAwBy'
    'R9hieQDa8VBQ3QQz8vLy1/LyCLoAAAAAouy88tjy6noo2Hx5duXu12LlXoIABABsKACa8qQanQfO8vLy8rzy8vLy8vLy8vIC8vDy'
    '8PLy8vLy8vLy8oZ5hfLy8vLO7/DyUOwI8KLy8vLy8vLyAAAAAAAb6vLy8uoaUAAAAAAAAABQAAAbAAAAAFEDARvGGgBvEAAAAAAA'
    'AAAA2AgAUQMA8PLy8vCq8vLy8vLy8qoaSKQI2PDy8vLy8vLvUBisA0jy8vKhu+ny6gIIOQAA4PLwI/LsloW8bnl5yvLy8s7m7gIA'
    'AAAAADbqCFAeAQB5eXl5eXl5hXl5eXl5eAQAeQ1bec7vYnms5vLyoZSd1vLy8tfy8vLy6lDw4PLy8vLO8vJ6zvJ9eXnl7vKheXl5'
    '7Bryenke7vHy8p3xUAAAAHYNAfDy8vLy8hoAAAAAAACiGhIAAAB1eQBseXB55VkbeQ15AQAAUQMAAAkAAFQDAPIa6nh5ee7y8vLu'
    '8lDYCAYAABLw8vLy8KSGnQJReV556fLyennmBPAAGwAAouzy8ltDSHos2Hd5eeXy8qF5eXmiDgBsJABI8KoInQFZeXl5eXl5eXl5'
    'eXl5eXkBW3leb8pE63h5ee7y7IZ5AfLy8vLp8vLX8tib8uPy8vLy8lDyyubyenl5nfHyhnl5yt0I8HkoW4Xy8qGF8hpRAAAMBAC8'
    'UOp6KNgEAAAAAAAA2AIAUQAAbywAdXl2KJ0BUXlVFQAAAG8oAFEzABt2AaLYCBgJAxLw8vKh8qoa6gIAAAAA8lDqCFDYYnkAbHlw'
    'yua88srmeQFQAFpwADbuAqHkBAB5KJ15eXl5eXl5eXl5eQQDdnl28HnceXl2eXl5eXl5eXl5eXl5eXl5UXh5cHl5eXl5eXl5eXh9'
    'eXnl8vKheXnlyoZ1eXl4eYXIhnl5eXl5eXl5eXl5eXl5eXl5KHl5Xnl55Z15eXl5eQBseXB55V6FeSh5AQAAUQAAAEgAUR4EHnkN'
    'eXl5eXl5eXl5eSgeAQB2DQB4KGx1eVt57giheXl58vLyenl5BPCiL3kHtvLy8spE8nooAHV5eXl5eXl5eXnHGgB4KBt28fKGeXDK'
    '8vLyzkSa8vLyofK88k4I7O8HqPLy8h3y8H15x3p5eXnlfXl5eXl5KDZ9eVt57vKheV558vLy1/Lg8vLy8vLy8vLy8vLy8vLy8vLy'
    '8vLu8qF5eXny8vJ6zu/y8vJQ7gLy7/Ly8vLyvFAAkIVR2PLy8u/y8gAAAAAAAADwoghaAFHkBwB5KHmF8uB9hekatAJReAQA6VDq'
    '1c7a8vLs1/Ha8vLy8uny8j5Q8hI8pNry8vLy8vLOTUh6eXju8vLyndby7AgYxw4An/LyvIaqhnkofXl5ecry8np5ebiGvIR5IvLy'
    '8vJ5Q3Z5eXl5eXl5eXl5eXl5eQ1aeXl4eXl5eXl5yvLy8nl5efHy8qHx8vLy8vLkvPLy8vKG8vJ9eXl5eXl55Xl5eXl5ecrmeXl2'
    'eZ2FoXl5eXYNAHh5KO7y8vKd8VAAAAAJAAAYUNhTeKRxeXB2eXl5eXl5eXl4XngAG3kBUXkEGHl5dvHy8n15eeXy8vLm8vLgGkhs'
    '8tjs8vLy8vKh5RbweXl5hfLyfXl5De4Ca3kEHs7y8nrKblWEAGx5AaLdvPB5Q5oCAAAAAAAASAAAHgQAeQ2ZeXl5eXl5eXl5KG8E'
    'AHYNAHgsAFp5W+XyUKHmuNfy8vLX8vK88KI47ALy8lDy6fLshunyfXl55u7yoeWdhewaSHEpHpny8vLuNFAAAQAAAAAAPgAkGwAA'
    'AAAAAAAAogIAAAAAAFEAbHkBGwwAAFoMAAAAAAAAAAAAAAAbAQCiGgAbCQDq8vLy8VBQGwAAAAAA8FDYCLoAAJQBUXkEAM4OdXko'
    'bwTwAAAAAADkCPB1DQB4eXl5eXl5eXl5eXl5AAMAbAAAAHgAAHkBUXl5eXl5eXl5eXl5eXl5AVF5VXh5eXl5eXl58ayGeXnK8vLy'
    'zubydFA2Wnla5e4CoXl5eHl5eXl5eXl5eXl5eXl4BAB5KHl5zt19eV4NUQAAeAQAXg11eShsAAAAAAAAAAAAAAAAAHgoAHV5dnl5'
    'cHl5XnkAAAAbAAAAHgAAWwEA2AgAeSh28fLyfYVZDQAAAAAAAKIa6gIRAHV5AGx5eXl5eXl5eXkcKABaeQA2eQFZeAQM6RrqgyzY'
    '8fLy8vHyUNgBAAAAAPBQ2FnwAm55H3l5eXnKep15eXleeQkeeXB5eWfweXl58fLyofLy8vLy8u/y8vIa8vLy8vLy8vLy8vLv8vJ5'
    'eXnx8vJ9helQ8ryh77zy1/Lyhs7yCAAAAAAAovLy8rzy7AIAAAAAAADqAgIAAAAkDAB4eW9n8aIdnQEGAAAAAAAABlAAUW8A2PJQ'
    'UNoIuvLy8vLy8hrwohrqCPLy8vLy8uzX8up9eVra8vLy5qDyohoAAAAA6vLg8pm8j+VehHl5edby8n2FzhoAAAADAQAABgAAJQB1'
    'eXl5eXl5eXl5eXl5eSgAdXlbeXl5eXleePLy8np5ee7y8vLu8vLwGvLITezy8vKh8fKGeXl9eXl5ynp5eXl5eXmihnlwyuby8nl5'
    'eRwJAHV5WuTy8vLy8vIAAAAAAAAA8AAAAABReQQAeSh5eXl4eXl2DVEAAAMAAFENAG8oAOryooZ5ecry8vLO8vICUNgIBqLa8vLy'
    '2vLwyg4AeHl4nYXyenl5KNsIBlsEAITy8n15ogU='
)
# The last byte has two padding trits.
PRIMARY = np.array([(byte // 3**i) % 3 for byte in base64.b64decode(PACKED, validate=True)
                    for i in range(5)][:CAP+1], dtype=np.uint8)
assert len(PRIMARY) == CAP + 1 and PRIMARY[CAP] == 0

DIGITS = ('0011222200102000111122110011101022222222000020221111222200112011'
         '0000202000002000111120110011200022222222000020021111222200112022'
         '002200112222001201201120')
ALTERNATE = np.array(list(map(int, DIGITS)), dtype=np.uint8)
assert len(ALTERNATE) == 152
H = np.array([0, 2, 1, 1, 0, 0, 1, 0], dtype=np.uint8)
P = np.array([[0,2,1,0], [1,0,2,1], [2,1,0,2]], dtype=np.uint8)


def minimum_code(items):
    # This secondary key reads the first position as the high bit.
    low = items[0]
    for x in items[1:]:
        low = np.minimum(low, x)
    key = (items[0] == low).astype(np.uint16)
    for x in items[1:]:
        key = 2 * key + (x == low)
    return key


def seven(t):
    assert len(t) == 7
    code = minimum_code(t)
    code = np.where(code == 42, 128 + minimum_code(t[::2]), code)
    code = np.where(code == 85, 144 + minimum_code(t[1::2]), code)
    return ALTERNATE[code]


def periodic(b, h, l):
    # b is the first four mask bits, h and l are arrays of letter bit planes.
    if b in (5, 10):
        x = [2 * ((h >> j) & 1) + ((l >> j) & 1) for j in range(int(b == 5), 15, 2)]
        if b == 5:
            return seven(x)
        return (seven(x[:7]) != 1).astype(np.uint8) + (seven(x[1:]) == 1)

    def rotation(j):
        return tuple((b >> ((j+i) % 4)) & 1 for i in range(4))

    r = max(range(4), key=rotation)
    assert rotation(r)[0] == 1
    rows = [16 * ((h >> j) & 15) + ((l >> j) & 15) for j in (r, r+4, r+8)]
    return P[H[minimum_code(rows)], 3-r]


# An entry is (mask, motif, is_following_window).
EXCEPTIONS = [(b * 4369 & CAP, b, False) for b in range(1, 15)]
EXCEPTIONS += [((b * 4369 ^ 32768) >> 1, b, True) for b in range(8, 15)]
assert len({x for x, _, _ in EXCEPTIONS}) == 21
TAG = np.zeros(CAP + 1, np.uint8)
for i, (x, _, _) in enumerate(EXCEPTIONS, 1):
    TAG[x] = i


def select(h, l):
    # Pair every high plane with every low plane. First position in bit zero.
    available = np.where(h == CAP, CAP, CAP ^ h)
    marks = available & (CAP ^ l)
    marks = np.where(marks == 0, available, marks)
    result = PRIMARY[marks]
    ii, jj = np.nonzero(TAG[marks])
    which = TAG[marks[ii,jj]]
    for ix, (m,b,following) in enumerate(EXCEPTIONS, 1):
        ids = which == ix
        if not ids.any():
            continue
        a, c = ii[ids], jj[ids]
        upper, lower = h[a,0], l[0,c]
        if following and b == 10:
            # Only the seven shared larger letters enter this test.
            t = [2 * ((upper >> j) & 1) + ((lower >> j) & 1) for j in range(1,14,2)]
            result[a,c] = (seven(t) == 1)
        elif following:
            # Drop the last letter and prepend a copy of a visible minimum.
            j = (m & -m).bit_length() - 1
            upper = ((upper << 1) & CAP) | ((upper >> j) & 1)
            lower = ((lower << 1) & CAP) | ((lower >> j) & 1)
            result[a,c] = (periodic(b, upper, lower) == 2)
        else:
            result[a,c] = periodic(b, upper, lower)
    return result


def f(window):
    """Zero-based choice of the 13-letter sample from a 15-letter word."""
    assert len(window) == 15
    z = ['ACGT'.index(x) for x in window]
    h = sum((v >> 1) << i for i,v in enumerate(z))
    l = sum((v & 1) << i for i,v in enumerate(z))
    return int(select(np.array([[h]], np.uint16), np.array([[l]], np.uint16))[0,0])


def lower():
    primitive = {}
    total = 0
    for p in (1,2,4,8,16):
        primitive[p] = 4**p - sum(primitive.values())
        assert primitive[p] % p == 0
        total += primitive[p] // p * ((p + 2) // 3)
    assert sum(primitive.values()) == 4**16
    return total


def enumerate_all():
    tab = np.empty((1 << 15, 1 << 15), dtype=np.uint8)
    cols = np.arange(1 << 15, dtype=np.uint16)[None,:]
    for i in range(0, 1 << 15, 128):
        tab[i:i+128] = select(np.arange(i, i+128, dtype=np.uint16)[:,None], cols)
    assert int(tab.max()) <= 2
    # Every pair of 14-bit planes specifies the middle 14 symbols uniquely.
    # The two free bits at each end supply all 16 ordered endpoint pairs.
    total = 0
    charged = 0
    parts = (0, 1 << 14)
    for u in range(0, 1 << 14, 64):
        before = [np.ascontiguousarray(tab[2*u+i:2*(u+64):2, j::2])
                  for i,j in product(range(2), repeat=2)]
        after = [tab[u+i:u+i+64, j:j+(1<<14)] for i,j in product(parts, repeat=2)]
        for a,b in product(before, after):
            assert a.shape == b.shape == (64, 1 << 14)
            assert not np.any(a > b + 1)
            charged += int(np.count_nonzero(a <= b))
            total += int(a.size)
    print("contexts", total, "charged", charged, "uncharged", total-charged, flush=True)
    assert total == 4**16 and charged == lower()
    return Fraction(charged, total)


# Optional extension to every ordered alphabet. These rank corrections
# cannot occur in the four-letter problem.
REFINE = {(0, 1, 2): 2,
 (0, 1, 2, 0): 0,
 (0, 1, 2, 1): 0,
 (0, 1, 2, 2): 0,
 (0, 1, 3, 2): 0,
 (0, 2, 3, 1): 0,
 (1, 2, 1, 0): 2,
 (1, 3, 2, 0): 2,
 (2, 0, 1): 0,
 (2, 0, 1, 2): 1,
 (2, 0, 1, 3): 1,
 (2, 1, 0): 0,
 (2, 1, 0, 1): 1,
 (2, 1, 0, 2): 1,
 (2, 1, 0, 3): 1,
 (2, 2, 1, 0): 2,
 (2, 3, 1, 0): 2,
 (3, 0, 1, 2): 1,
 (3, 1, 0, 2): 1}


def mask_high(t):
    m = min(t)
    return sum(int(x == m) << (len(t)-1-i) for i,x in enumerate(t))


def B(t):
    assert len(t) == 7
    a = mask_high(t)
    if a in (42,85):
        u = tuple(v for v in t if v != min(t))
        values = sorted(set(u))
        key = tuple(values.index(x) for x in u)
        if key in REFINE:
            return REFINE[key]
        a = (128 if a == 42 else 144) + mask_high(u)
    return int(DIGITS[a])


def phase(b):
    return max(range(4), key=lambda j: tuple((b >> ((j+i) % 4)) & 1 for i in range(4)))


def row_value(b, t):
    r = phase(b)
    rows = [t[i:i+4] for i in (r,r+4,r+8)]
    return (int(H[mask_high(rows)]) + r) % 3


MOTIFS = {m:b for m,b,s in EXCEPTIONS if not s}
FOLLOW = {m:b for m,b,s in EXCEPTIONS if s}


def ordered(window):
    """Variant for an arbitrary finite ordered alphabet. Rows use lex order."""
    t = tuple(window)
    assert len(t) == 15
    m = min(t)
    u = sum(int(x == m) << i for i,x in enumerate(t))
    if u in FOLLOW:
        b = FOLLOW[u]
        if b == 10:
            return int(B(t[1:14:2]) == 1)
        return int(row_value(b, (m,) + t[:14]) == 2)
    if u not in MOTIFS:
        return int(PRIMARY[u])
    b = MOTIFS[u]
    if b == 5:
        return B(t[1::2])
    if b == 10:
        return int(B(t[:14:2]) != 1) + int(B(t[2::2]) == 1)
    return row_value(b, t)


def period(t):
    return next(p for p in (1,2,4,8,16) if p <= len(t) and t[p:] + t[:p] == t)


def check_circle(values, p):
    assert len(values) == 16 and all(x in (0,1,2) for x in values)
    assert values[p:] + values[:p] == values
    jumps = [1 + values[(i+1)%16] - values[i] for i in range(16)]
    assert min(jumps) >= 0 and sum(jumps) == 16
    assert sum(d > 0 for d in jumps) == (16 // p) * ((p+2)//3)


def check_alternating():
    # The eight intervening symbols have a mask of their own.
    def test(a, p):
        v = []
        for x,y in zip(a, a[1:]+a[:1]):
            h = int(x != 1) + int(y == 1)
            assert (h == 2) == (y == 1)
            v.extend([h,y])
        check_circle(v, p)

    assert all(len(set(k)) >= 3 for k in REFINE)
    n = 0
    for code in range(1,256):
        bits = tuple((code >> j) & 1 for j in range(8))
        if period(bits) == 2:
            for t in product(range(1,5),repeat=4):
                if len(set(t)) != max(t):
                    continue
                it = iter(t)
                u = tuple(0 if bit else next(it) for bit in bits)
                a = [B((u+u)[j:j+7]) for j in range(8)]
                test(a, 2*period(u))
                n += 1
        else:
            choices = []
            for j in range(8):
                key = sum(x << (6-i) for i,x in enumerate((bits+bits)[j:j+7]))
                choices.append(range(3) if key in (0,42,85) else (int(DIGITS[key]),))
            for a in product(*choices):
                test(a, 2*period(bits))
                n += 1
    assert n == 451
    print("alternating cases", n, flush=True)


def check_rows():
    count = 0
    for b in sorted(set(MOTIFS.values()) - {5,10}):
        r = phase(b)
        unit = tuple((b >> ((i+r)%4)) & 1 for i in range(4))
        assert unit[0] == 1
        col = unit.index(0)
        for ranks in product(range(1,5),repeat=4):
            if len(set(ranks)) != max(ranks):
                continue
            aligned = tuple(0 if unit[i] else v if i == col else 1
                            for v in ranks for i in range(4))
            t = aligned[-r:] + aligned[:-r] if r else aligned
            assert period(t) == 4*period(ranks)
            offsets = []
            for i in range(16):
                w = (t+t)[i:i+15]
                motif = sum(int(x == 0) << j for j,x in enumerate(w[:4]))
                assert (phase(motif) + i) % 4 == r
                x = ordered(w)
                if motif >= 8:
                    assert row_value(motif, (0,)+w[1:]) == x
                offsets.append(x)
            check_circle(offsets, period(t))
            count += 1
    assert count == 900
    print("row cases", count, flush=True)


def check_masks():
    # A mask with period 8 can lift to 16 with exactly twice the charge count.
    counts = [0]*4
    for code in range(1, 65536):
        t = tuple((code >> j) & 1 for j in range(16))
        p = period(t)
        if p <= 4:
            counts[0] += 1
            continue
        win = [((code | (code << 16)) >> j) & CAP for j in range(16)]
        centers = [j for j,u in enumerate(win) if u in MOTIFS or u in (0,CAP)]
        followers = [j for j,u in enumerate(win) if u in FOLLOW]
        out = [int(PRIMARY[u]) for u in win]
        if centers:
            assert len(centers) == 1 and p == 16
            j = centers[0]
            b = win[j] & 15
            assert ((code | (code << 16)) >> j) & 65535 == ((4369 * b) ^ 32768)
            nxt = (j+1) % 16
            assert followers == ([nxt] if 8 <= b <= 14 else [])
            if followers:
                assert FOLLOW[win[nxt]] == b
            for x in ((0,) if b == 15 else range(3)):
                out[j] = x
                if followers:
                    out[nxt] = int(x == 2)
                check_circle(out,p)
            counts[1] += 1
        else:
            assert len(followers) <= 1
            for choice in product((0,1),repeat=len(followers)):
                for j,x in zip(followers,choice):
                    out[j] = x
                check_circle(out,p)
            counts[2+len(followers)] += 1
    assert counts == [15,256,65152,112]
    print("outer mask counts", counts, flush=True)


if __name__ == '__main__':
    print("w = 3, k = 13, alphabet size = 4, selector = f")
    check_rows()
    check_alternating()
    check_masks()
    answer = str(enumerate_all())
    print(json.dumps({"interval": [answer,answer]}))
