# Size-16 Tanglegram with Crossing Number `crt(T) = 48`

This certified submission improves the lower bound on the maximum tanglegram crossing number for `n = 16` leaves from the published record `gamma(16) >= 44` (Czabarka–Liu–Székely 2024) to **`gamma(16) >= 48`**.

## Construction

Both trees `L` and `R` in `object.json` are complete balanced rooted binary trees on the 16 leaves `0..15`, with leaf order:

- `L`: `[[[[0, 1], [2, 3]], [[4, 5], [6, 7]]], [[[8, 9], [10, 11]], [[12, 13], [14, 15]]]]`
- `R`: `[[[[8, 1], [13, 4]], [[6, 15], [3, 11]]], [[[0, 14], [5, 10]], [[7, 9], [12, 2]]]]`

## Verification

`run.py` exhaustively evaluates all `2^14 = 16,384` non-root left-tree layouts in Gray-code order and minimizes the right-tree flip choices at every internal vertex of `R`, certifying `crt(T) = 48` exactly.
