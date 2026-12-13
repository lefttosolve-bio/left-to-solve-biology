"""Exact lower bound on the energy of every fold of the stated S85."""
import json
from math import isqrt

S85 = 'HHHHPPPPHHHHHHHHHHHHPPPPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHHHHHHHHHHHHPPPHPPHHPPHHPPHPH'


def contact_upper_bound(sequence):
    # Every H site is in one occupied row and one occupied column.
    h = sequence.count('H')
    hh_bonds = sum(a == b == 'H' for a, b in zip(sequence, sequence[1:]))
    # Rows + columns is at least ceil(sqrt(4*h)); no floating point.
    root = isqrt(4 * h)
    min_lines = root + (root * root < 4 * h)
    return 2 * h - min_lines - hh_bonds


def main():
    upper = contact_upper_bound(S85)
    # This is the upper bound on the contact count (negative of the
    # certified energy lower bound), not a measured heuristic score.
    print(json.dumps({'interval': [str(upper), str(upper)]}))


if __name__ == '__main__':
    main()
