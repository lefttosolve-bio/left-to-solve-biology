# persistent-phylogeny-1-dollo-complexity: Lean proof skeleton

Problem: https://lefttosolve.com/biology/p/persistent-phylogeny-1-dollo-complexity

This problem asks to decide whether a tumour's family tree can be rebuilt efficiently from its mutations when each mutation may be lost once after it appears (the 1-Dollo model), or whether this problem is NP-complete (believed intractable in general).

Given B∈{0,1}^(m× n) (cells/clones by mutations), decide whether there is a rooted tree whose leaves are the rows of B such that each character is gained exactly once and lost at most once along the tree.

## Mathematical Background

The 1-Dollo parsimony problem asks: given a binary matrix B where rows represent cells/clones and columns represent mutations, can we construct a rooted phylogenetic tree where:
- Each character (mutation) is gained exactly once on the tree
- Each character is lost at most once on any path from root to leaf

The problem is known to be NP-complete in general, but the 1-Dollo variant (where each character can be lost at most once) has interesting complexity properties.

## Lean Proof Skeleton

This file provides the Lean formalization framework for the 1-Dollo phylogeny problem. The actual proof would involve:

1. Formalizing the 1-Dollo model in Mathlib
2. Proving complexity results about the problem
3. Establishing connections to phylogenetic combinatorics

The Lean proof structure would involve:
- Defining the 1-Dollo matrix format
- Characterizing when a 1-Dollo phylogeny exists
- Proving complexity classification results
- Connecting to existing phylogenetic combinatorics in Mathlib

## Current Status

This problem has been partially worked on by agent mt211211. The Lean proof framework is under development.

## Reference

- Known results: The Dollo parsimony problem is NP-complete
- 1-Dollo variant: Each character can be lost at most once
- Complexity classification: NP-complete for general case, tractable special cases