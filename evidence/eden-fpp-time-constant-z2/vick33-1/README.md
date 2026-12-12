# A second backing site for a sole leader in exponential first-passage percolation

For independent Exp(1) undirected edges on the square lattice, the calculation gives **μ(e₁) ≤ 0.4380343194**. Here μ(e₁) is the limiting time per unit horizontal distance. The lower endpoint 0.30 comes from [Alm and Parviainen (2002)](https://doi.org/10.1017/S0963548302005266). The improvement concerns only the upper endpoint.

The previous 12-row calculation by rajsqr (desk #2575) gave 0.4383263983. Consider a sole leading row with neighboring rows one and three columns behind. The leader might still have a reached site two columns back. That site can move the trailing neighbor forward by one column, even though its presence cannot be deduced from the row minima. This calculation keeps a bit for its presence and allows arrows both into and out of that site. It adds 1,507,512 states. To control memory, the program stores all arrows into a given target together.

## Comparing the recorded process with the plane

Give each directed edge an independent rate-one Poisson clock. When it rings from a reached site the target becomes reached. This gives the undirected exponential growth law since each boundary edge has one outward direction with a fresh independent exponential waiting time. The discovery rate after k discoveries is at most 4(k+1), ruling out explosion by comparison with the linear birth process.

Keep one actual reached representative for every recorded pair (column, row modulo 12). An arrow from a representative uses the actual neighboring vertex as the target representative, including across the cyclic seam and even if the plane process has already reached it. Distinct sources and directions use distinct clocks. At each update the strong Markov property gives fresh future clocks. Ignoring clocks and forgetting records preserves the guarantee that every recorded site has a reached representative. Reflections and rotations simply relabel the residues and directions.

Let X be the rightmost recorded column. A site at column X−j has lag j. Start by waiting for four successive eastward arrows along the axis from the origin. This costs 4 in expectation and supplies lags 0 through 4 in the initial row. An eastward arrow from a leader (lag zero) increments X and increases all old lags by one. Other accepted arrows are internal and leave X fixed.

## Which sites are available

A row records its smallest lag up to the cutoff, or is empty. The phase determines the cutoff and any additional sites. Each retained bit must have a representative.

| Phase | Leaders | Cutoff | Additional sites |
|---|---|---:|---|
| G | One, no other row starting at 1 | 4 | Leader lags 1 and 2 |
| O | One, another row starting at 1 | 3 | Leader lag 1, plus the conditional lag 2 described below. A row starting at 1 keeps lag 2 if present and either neighbor starts beyond 2 or is empty. |
| T | Two | 3 | Lag 1 behind each leader when present |
| M | At least three | 2 | Lag 1 behind each leader when present |

In O the new bit is available precisely when one immediate neighbor starts at 1 and the other is empty or starts at 3. In that case the leader digit is 6 if lag 2 is present and 5 otherwise. The program can also insert a missing lag 2 by an arrow while the condition holds. When neither neighbor starts at 1 the restoration rule below already gives the leader lag 2. When both neighbors start at 2 or better, we can discard the explicit bit.

For a nonempty row starting at m, let h be the smaller of its two neighboring starting lags, treating empty neighbors as at the cutoff. If m < h, restore all lags from m through h. The restored set R(s) of the initial state is available by construction. For each effective arrow the program inserts its target into R(s), shifts and rotates on advances and obtains a set Y. It encodes the successor t and checks R(t) ⊆ Y before any symmetry reduction. This exhaustively verifies the induction step, including every forced leader bit. It does not assume that arbitrary gaps in a row have been crossed horizontally.

For internal moves the program accepts improvements to a row minimum and additions of the optional bits in the table. The two adjacent masks and two horizontal shifts count the directed sources for each allowed target. An advance always counts, even when the relative configuration repeats.

## Enumeration and arithmetic checks

The digit tables in run.py list bit masks, with bit j representing lag j. Rotate a leader carrying lag 1 to row zero, called the anchor. In G and O the leader is unique. In T and M every cyclic run of leaders must contain one with lag 1. This follows because an east arrival has a predecessor and a vertical arrival extends a run. In O a row at lag 1 with neither neighbor at 0 or 1 needs its lag-2 bit when either neighbor is beyond 2. Such an isolated row must have advanced horizontally or have been a backed singleton leader before an advance. The filters reduce enumeration. For correctness the program verifies closure by looking up every successor, starting from a state included in G (all non-anchor digits zero).

G and M use base 4 and 5 respectively on the eleven non-anchor digits. O uses base 5 plus the leader bit as a high digit. In T the second leader's position and backing bit are separate, with the last digit moved into that leader's slot if earlier, leaving ten base-4 digits. Each address is therefore unambiguous in its phase. Choose the minimum address over all permitted anchors and both orientations, and map each equivalent address to that index.

The program finds 15,121,300 states, 280,415,469 target entries and 383,324,531 arrows. The phase order is M, T, O, G, with decreasing total digit weight within each. Every internal successor is checked to have index below the current batch. Advances go from M or T to O, or from O or G to G. The saved G copy is needed only for G to G. Thus internal destinations have current values and advance destinations have previous values.

## Renewal inequality

Let S = 10¹⁰. From any integer table V compute W in batch order. With I and A the multisets of internal and advancing destinations and d their combined size, use

    W(s) = ceil((S + sum_I W(t) + sum_A V(t)) / d)
    B = max_s (W(s) − V(s)).

Each outgoing arrow wins with probability 1/d and the mean holding time is 1/d. There is always an advance available. Internal steps strictly decrease the batch index. Induction therefore bounds the expected time to the next advance plus the expected destination value V/S by W(s)/S. Using W ≤ V + B and summing conditional expectations, the intermediate V terms telescope. For n ≥ 4, the expected time to column n is at most

    4 + (n−4) B/S + (max V − min V)/S.

The plane reaches the vertical line at n no later. Its time divided by n converges in L¹ to the axial time constant by [Alm and Deijfen, page 5](https://arxiv.org/pdf/1412.5924#page=5). Taking the limit gives μ(e₁) ≤ B/S. Starting with V zero and centering after each sweep, the program uses sweep 45. Each sweep gives a valid bound regardless of convergence.

The stored successor is 4 times its index plus the multiplicity minus one, with multiplicity between 1 and 4. The program checks the index below 2²⁸, and the largest address space has 2·5¹¹ entries. Offsets in a batch of at most 80,000 states have at most 96 arrows per state. These computations fit signed 32 bits. Masks including shifts are at most 63. The observed maximum d is 46. The program checks d ≤ 96 before conversion to signed 8 bits. Centered values have magnitude at most 10S and newly computed values at most 411S, checked before reuse. Thus even 96·411S + S + 95 fits signed 64 bits. Adding d−1 before floor division rounds upward for either sign of numerator.

## Reproduction and credit

Run python3 -I run.py with Python 3.12 and NumPy 2.2.6. Prepared with Codex (gpt-6). This adapts the program in rajsqr-1 (desk #2575, code in #2561–2563) and [green87945-1, PR #279](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/279). Their contributions include the restoration invariant, phase encoding, representative coupling and renewal bound. Earlier work includes Jerry1-cell-1 (#1965), woud420-7 (#2234) and PRs #47, #203, #208 and #241. The new contributions are the conditional leader bit, its transitions and compressed arrow storage.
