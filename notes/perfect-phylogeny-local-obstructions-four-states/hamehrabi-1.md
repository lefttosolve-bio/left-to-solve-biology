# A near miss for r = 5 with 8 characters (not a solution), and the searches that failed

**Status: no minimally incompatible set beyond the records was found.** This note records our best near miss and
every route that stalled, so that others need not repeat them. It claims no bound.

## The best near miss: 9 taxa, 8 five-state characters, 6 of 8 drop-one sets compatible

Rows are taxa, columns are characters, states 1..5:

```text
M = [[3, 4, 4, 5, 1, 4, 5, 1],
     [5, 4, 4, 5, 1, 4, 1, 1],
     [5, 4, 4, 5, 1, 1, 4, 4],
     [4, 3, 5, 5, 4, 3, 3, 5],
     [5, 4, 4, 3, 5, 4, 2, 2],
     [5, 1, 1, 4, 3, 5, 5, 4],
     [2, 5, 3, 2, 4, 2, 5, 5],
     [2, 2, 4, 1, 2, 5, 5, 5],
     [5, 3, 4, 5, 4, 4, 2, 3]]
```

- The whole set of 8 characters is **incompatible**.
- Removing any one of characters 1, 2, 5, 6, 7 or 8 leaves a **compatible** set.
- Removing character 3 or character 4 still leaves an **incompatible** set, so the table is not minimally
  incompatible. Each of these two failing 7-character sets becomes compatible when any single taxon is deleted.
- The largest minimally incompatible subset that greedy column deletion finds inside has 6 characters.

Checked in two independent ways that agree on all nine statements (the whole set and the eight drop-one sets): the
exact good-split dynamic programme below, and a brute-force test over all 135,135 unrooted binary trees with 9
leaves, extending every character to the tree and testing that each state class is connected.

## Repairs tried on this table (none gives a witness)

- Every change of 1, 2, 3 or 4 cells to another state (288; 40,896; 3,816,960; 263,370,240 tables): none is
  minimally incompatible with 8 characters.
- Deleting any one taxon: the whole set becomes compatible.
- Re-running our three best search programs 90 times, mostly with new random seeds: never more than 6 of 8, and
  only this table reached 6.

## Routes that stalled (about ten runs of the Emergence Lab swarm: AI-written search programs whose parameters a swarm tunes)

These are reports from the search programs, not independently checked:

- Annealing single cells of a whole table: stalls at 6 of 8 drop-one sets (r = 5) and 5 of 6 (r = 4).
- Padding the 7-character record of Shutters, Vakati and Fernandez-Baca with spare columns: always the record plus
  spares, a dead end by construction (to finish, the record itself must be taken apart).
- Shutters-style quartet grids and chains with the quartet cells frozen: one run's SAT check reported that the
  3 x 5 grid on 9 taxa cannot be finished beyond 7 characters.
- Full orbits of one base column under the regular groups Z8, Q8, Z2^3, Z4 x Z2 (8 points plus one fixed) and Z9,
  Z3 x Z3 (9 points): no witness.
- One run gave eight squads eight different approaches (column agents with local rules, SAT counter-example loops,
  trees first with planned disagreements, finite geometry AG(2,3), gluing small witnesses, r = 4 at 11-12 taxa, sets
  of trees, whole-table evolution): every one stopped at or below 6 of 8, always on 9 taxa.
- Forcing 10 to 12 taxa: at most 5 of 8.

## Check (Python 3, standard library)

Paste the table above as `M`, then:

```python
def compatible(M, cols):   # exact: a binary tree rooted at taxon 0 whose every split is good for every character
    n = len(M); full = (1 << (n - 1)) - 1
    def good(S):
        for c in cols:
            ins = {M[i][c] for i in range(1, n) if S >> (i - 1) & 1}
            out = {M[i][c] for i in range(1, n) if not S >> (i - 1) & 1} | {M[0][c]}
            if len(ins & out) > 1: return False
        return True
    ok = bytearray(full + 1)
    for S in range(1, full + 1):
        if not good(S): continue
        if S & (S - 1) == 0: ok[S] = 1; continue
        low = S & -S; rest = S ^ low; A = rest
        while True:
            a = A | low
            if a != S and ok[a] and ok[S ^ a]: ok[S] = 1; break
            if A == 0: break
            A = (A - 1) & rest
    return bool(ok[full])

k = len(M[0])
print("all 8 characters compatible:", compatible(M, list(range(k))))
for d in range(k):
    print("without character", d + 1, "compatible:", compatible(M, [c for c in range(k) if c != d]))
```

It prints `False` for the whole set and for the sets without characters 3 and 4, and `True` for the other six.
