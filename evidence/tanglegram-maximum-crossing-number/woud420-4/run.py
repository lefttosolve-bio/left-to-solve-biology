"""Compute the maximum minimum crossing number of a small tanglegram exactly."""
from functools import lru_cache
from math import prod
import json
import sys
import time

import numpy as np


@lru_cache(maxsize=None)
def shapes(n):
    if n==1:
        return ((),)
    found=[]
    for a in range(1,n//2+1):
        b=n-a
        for first in shapes(a):
            for second in shapes(b):
                if a<b or first<=second:
                    found.append((first,second))
    return tuple(found)


def canonical_labels(shape):
    current=iter(range(100))
    def fill(node):
        return tuple(fill(x) for x in node) if node else next(current)
    return fill(shape)


def layouts(tree):
    if isinstance(tree,int):
        yield (tree,)
        return
    a,b=tree
    for left in layouts(a):
        for right in layouts(b):
            yield left+right
            yield right+left


def root_fixed_layouts(tree):
    left,right=tree
    for a in layouts(left):
        for b in layouts(right):
            yield a+b


def right_trees(n):
    """Every rooted binary tree on fixed labels; each row lists its split masks."""
    current=np.empty((1,0,2),dtype=np.uint16)
    for leaves in range(1,n):
        count=len(current)
        grow=np.empty((count*(2*leaves-1),leaves,2),dtype=np.uint16)
        new_leaf=np.uint16(1<<leaves)
        for j in range(2*leaves-1):
            dst=grow[j*count:(j+1)*count]
            position=(np.full(count,1<<j,dtype=np.uint16) if j<leaves
                      else current[:,j-leaves,0]|current[:,j-leaves,1])
            dst[:,-1,0]=position
            dst[:,-1,1]=new_leaf
            marked=(current & position[:,None,None])==position[:,None,None]
            dst[:,:-1,:] = current | (marked.astype(np.uint16)*new_leaf)
        current=grow
        expected=prod(range(1,2*leaves,2))
        if len(current)!=expected:
            raise ArithmeticError(f"wrong count for {leaves+1} leaves")
    return current


def pair_tables(n):
    masks=np.arange(1<<n,dtype=np.uint16)
    bits=((masks[:,None]>>np.arange(n,dtype=np.uint16))&1).astype(np.int16)
    counts=bits.sum(axis=1,dtype=np.int16)
    order=np.tril(np.ones((n,n),dtype=np.int16),k=-1)
    inversion=bits@order@bits.T
    products=counts[:,None]*counts[None,:]
    costs=np.minimum(inversion,products-inversion).astype(np.uint8)
    return bits,costs


def rows_for_shape(shape,bits,n):
    left=canonical_labels(shape)
    replace=[]
    for order in root_fixed_layouts(left):
        rank=np.empty(n,dtype=np.uint16)
        rank[list(order)]=np.arange(n,dtype=np.uint16)
        converted=bits.astype(np.uint16)@(np.uint16(1)<<rank)
        replace.append(converted)
    if len(replace)!=(1<<(n-2)) or len({x.tobytes() for x in replace})!=len(replace):
        raise ArithmeticError("left layouts repeat or omit child flips")
    return left,replace


def scores(masks,remap,cost):
    ranks=remap[masks]
    return np.sum(cost[ranks[:,:,0],ranks[:,:,1]],axis=1,dtype=np.uint8)


def decode(masks,leaf_set):
    if leaf_set.bit_count()==1:
        return leaf_set.bit_length()-1
    pairs=[(int(a),int(b)) for a,b in masks if int(a)|int(b)==leaf_set]
    if len(pairs)!=1:
        raise ArithmeticError("split masks are not a rooted binary tree")
    a,b=pairs[0]
    if not a or not b or a&b:
        raise ArithmeticError("invalid child masks")
    return (decode(masks,a),decode(masks,b))


def number_direct(left,right):
    best=10_000
    for a in layouts(left):
        for b in layouts(right):
            ranks={j:i for i,j in enumerate(b)}
            c=sum(ranks[i]>ranks[j] for p,i in enumerate(a) for j in a[p+1:])
            best=min(best,c)
    return best


def grown_tree_batches(n,chunk=96_000):
    base=right_trees(n-1)
    m=n-1
    leaf=np.uint16(1<<m)
    for slot in range(2*m-1):
        for start in range(0,len(base),chunk):
            current=base[start:start+chunk]
            number=len(current)
            dst=np.empty((number,m,2),dtype=np.uint16)
            position=(np.full(number,1<<slot,dtype=np.uint16) if slot<m
                      else current[:,slot-m,0]|current[:,slot-m,1])
            dst[:,-1,0]=position
            dst[:,-1,1]=leaf
            affected=(current & position[:,None,None])==position[:,None,None]
            dst[:,:-1,:]=current | (affected.astype(np.uint16)*leaf)
            yield dst


def filtered_batches(n, cost, score):
    leaf = np.uint16(1 << (n - 1))
    m = n - 1
    # Stream the penultimate order at size eleven to keep memory bounded.
    if m >= 10:
        base_batches = grown_tree_batches(m)
    else:
        all_base = right_trees(m)
        base_batches = (all_base[i:i+96_000] for i in range(0, len(all_base), 96_000))
    for base in base_batches:
        left = base[:, :, 0]
        right = base[:, :, 1]
        cost_base = cost[left, right].astype(np.int16)
        totals = cost_base.sum(axis=1, dtype=np.int16)
        delta_left = cost[left | leaf, right].astype(np.int16) - cost_base
        delta_right = cost[left, right | leaf].astype(np.int16) - cost_base
        for position in range(2*m-1):
            cluster = (np.full(len(base), 1 << position, dtype=np.uint16) if position < m
                       else left[:, position-m] | right[:, position-m])
            a_contains = (left & cluster[:, None]) == cluster[:, None]
            b_contains = (right & cluster[:, None]) == cluster[:, None]
            updated = np.where(a_contains, delta_left, np.where(b_contains, delta_right, 0))
            identity_cost = totals + updated.sum(axis=1, dtype=np.int16)
            # The new sibling merge contributes zero in the identity order.
            keep = identity_cost > score()
            result = np.empty((np.count_nonzero(keep), m, 2), dtype=np.uint16)
            result[:, :-1, 0] = left[keep] | (a_contains[keep].astype(np.uint16) * leaf)
            result[:, :-1, 1] = right[keep] | (b_contains[keep].astype(np.uint16) * leaf)
            result[:, -1, 0] = cluster[keep]
            result[:, -1, 1] = leaf
            # This checks the incremental expression on every surviving batch.
            exact = cost[result[:, :, 0], result[:, :, 1]].sum(axis=1, dtype=np.int16)
            if not np.array_equal(exact, identity_cost[keep]):
                raise ArithmeticError("global pruning formula failed")
            yield len(base), result


def layout_symmetries(shape):
    """Lexicographic comparisons sufficient for a representative under the swaps."""
    comparisons=[]
    def descend(node,first):
        if not node:
            return 1
        a,b=node
        left=descend(a,first)
        right=descend(b,first+left)
        if a==b:
            assert left==right
            comparisons.append((np.arange(first,first+left),
                                np.arange(first+left,first+left+right)))
        return left+right
    descend(shape,0)
    return sorted(comparisons,key=lambda item:len(item[0]))


def label_packing(bits,n):
    sizes=bits.sum(axis=1,dtype=np.uint64)
    row=np.left_shift(np.uint64(1),sizes)
    pack=[]
    group=64//n
    for first in range(0,n,group):
        lanes=bits[:,first:first+group].astype(np.uint64)*row[:,None]
        shifts=n*np.arange(lanes.shape[1],dtype=np.uint64)
        pack.append((lanes<<shifts).sum(axis=1,dtype=np.uint64))
    return pack


def right_profiles(masks,pack,n):
    flattened=masks.reshape(len(masks),-1)
    levels=[np.bitwise_or.reduce(item[flattened],axis=1) for item in pack]
    labels=np.empty((len(masks),n),dtype=np.uint16)
    group=64//n
    for i in range(n):
        labels[:,i]=(levels[i//group]>>(n*(i%group)))&((1<<n)-1)
    return labels


def canonical_pool(profiles,swaps):
    keep=np.ones(len(profiles),dtype=bool)
    for left,right in swaps:
        if len(left)==1:
            keep &= profiles[:,left[0]]<=profiles[:,right[0]]
        else:
            better=np.zeros(len(profiles),dtype=bool)
            same=np.ones(len(profiles),dtype=bool)
            for a,b in zip(left,right):
                x,y=profiles[:,a],profiles[:,b]
                better |= same&(x<y)
                same &= x==y
            keep &= better|same
    return np.flatnonzero(keep).astype(np.int32)


SEEDS = {
    9: (((0, (1, 2)), ((3, (4, 5)), (6, (7, 8)))),
        (((0, (4, 7)), ((1, 6), 5)), ((2, 3), 8))),
    10: (((0, 1), (((2, 3), (4, 5)), ((6, 7), (8, 9)))),
         ((((0, 9), 3), (4, 6)), (((1, 5), 7), (2, 8)))),
    11: (((0, (1, 2)), ((3, (4, 5)), ((6, 7), (8, (9, 10))))),
         ((((0, 10), 5), (((2, 7), 3), 8)), (((1, 9), 4), 6))),
}


def exhaustive(n,verbose=False):
    start=time.monotonic()
    bits,cost=pair_tables(n)
    all_shapes=shapes(n)
    expected={4:2,5:3,6:6,7:11,8:23,9:46,10:98,11:207}
    if n in expected and len(all_shapes)!=expected[n]:
        raise ArithmeticError("wrong number of unordered left shapes")
    witness = SEEDS.get(n)
    max_score = number_direct(*witness) if witness else -1
    chosen_layouts={}
    sample = np.concatenate([x[::max(1, len(x)//12)] for _, (_, x) in
                             zip(range(48), filtered_batches(n, cost, lambda: -1))])
    rotations = {
        cut: bits.astype(np.uint16) @ (np.uint16(1) << ((np.arange(n) - cut) % n))
        for cut in range(1, n//2+1)
    }
    rotations = {cut: index.astype(np.uint16) for cut, index in rotations.items()}
    for shape in all_shapes:
        labeled,orders=rows_for_shape(shape,bits,n)
        sample_best=np.full(len(sample),100,dtype=np.uint8)
        ordering=[]
        for i,remap in enumerate(orders):
            a=scores(sample,remap,cost)
            sample_best=np.minimum(sample_best,a)
            ordering.append((int(np.sum(a)),i))
        best_sample=int(sample_best.max())
        if best_sample>max_score:
            max_score=best_sample
            r=sample[int(sample_best.argmax())]
            witness=(labeled,decode(r,(1<<n)-1))
        cut = next(len(order) for order in layouts(labeled[0]))
        swaps = layout_symmetries(shape)
        swap_key = tuple((int(left[0]), len(left)) for left, _ in swaps)
        chosen_layouts[shape] = (labeled, [orders[i] for _, i in sorted(ordering)],
                                 swaps, cut, swap_key)
    if verbose:
        print(f"confirmed lower bound {max_score} by the fixed sample",file=sys.stderr,flush=True)

    examined=0
    discarded=0
    batches=0
    trees=0
    rejected_before_shapes=0
    chosen=label_packing(bits,n)
    for original_size, batch in filtered_batches(n, cost, lambda: max_score):
        rejected_before_shapes+=original_size-len(batch)
        if len(batch):
            tags = right_profiles(batch, chosen, n)
            gates = {cut: scores(batch, index, cost) for cut, index in rotations.items()}
        else:
            tags = np.empty((0,n), dtype=np.uint16)
            gates = {cut: np.empty(0, dtype=np.uint8) for cut in rotations}
        canonical = {}
        for left, orderings, swaps, cut, swap_key in chosen_layouts.values():
            if swap_key not in canonical:
                canonical[swap_key] = canonical_pool(tags, swaps)
            pool = canonical[swap_key]
            pool = pool[gates[cut][pool] > max_score]
            examined+=len(pool)
            best=np.full(len(pool),100,dtype=np.uint8)
            for remap in orderings:
                current=scores(batch[pool],remap,cost)
                best=np.minimum(best,current)
                keep=best>max_score
                discarded+=len(keep)-int(np.count_nonzero(keep))
                pool,best=pool[keep],best[keep]
                if not len(pool):
                    break
            if len(pool):
                best_id=int(best.argmax())
                max_score=int(best[best_id])
                witness=(left,decode(batch[pool[best_id]],(1<<n)-1))
                discarded+=len(pool)
        batches+=1
        trees+=original_size
        if verbose and batches%12==0:
            print(f"{trees} right trees, {rejected_before_shapes} globally discarded, maximum {max_score}, {time.monotonic()-start:.2f}s",
                  file=sys.stderr,flush=True)
    if discarded!=examined or trees!=prod(range(1,2*n-2,2)):
        raise ArithmeticError("layout certificate did not cover every checked pair")
    if not witness or number_direct(*witness)!=max_score:
        raise ArithmeticError("independent direct recount of the witness failed")
    return max_score,witness,trees*len(all_shapes),examined


def main():
    orders = (int(sys.argv[1]),) if len(sys.argv) > 1 else (8, 9, 10, 11)
    expected = {8: 9, 9: 11, 10: 15, 11: 18}
    for n in orders:
        if not 4 <= n <= 11:
            raise ValueError("the checker supports orders four through eleven")
        score, witness, count, examined = exhaustive(n, True)
        if n in expected and score != expected[n]:
            raise ArithmeticError(f"unexpected maximum at order {n}: {score}")
        print(f"{count} pairs of a left shape and a right labelled tree, size {n}")
        print(f"{examined} pairs scoring above the preliminary bounds")
        print(json.dumps({"n": n, "maximum": score,
                          "left": witness[0], "right": witness[1], "matching": "identity"}))
    print(json.dumps({"interval": [str(score), str(score)]}))


if __name__ == "__main__":
    main()
