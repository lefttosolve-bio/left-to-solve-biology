# Exponentially long attractive cycles with no negative local cycle

The truth indicator of the [catalog implication](https://lefttosolve.com/biology/p/and-net-attractive-cycle-local-negative-cycle) is **0**. The finite certificate here is a 22-variable AND-net with a **68-state** attractive cycle. It checks all 4,194,304 local graphs. The last line of `python3 -I run.py` is the exact enclosure `{"interval": ["0", "0"]}`.

[jaykobdetar, PR 56](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/56) already gave a counterexample. The seed below is the sparse member of [woud420's family, PR 318](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/318), also described in desk note 2600. The question comes from [Ruet, §3.4](https://arxiv.org/abs/1512.01573). The contribution here concerns how long a deterministic trap can be under the local sign constraint.

**Additional theorem.** For every integer $n=12+10r+s$ with $r\ge0$ and $0\le s<10$, there is an AND-net with no negative local cycle whose unique terminal strongly connected component in the asynchronous state graph is an attractive cycle of least period

$$
(44+2s)2^r-20.
$$

All coordinates flip. A single fixed sequence of $12+14r+s$ update attempts takes every initial state to the cycle. The global interaction digraph is strongly connected and both maximum degrees are at most four. In particular the period grows exponentially with dimension. This is an existence result. It gives no optimality claim about the exponent or the dimension of a first counterexample. The proof below uses small finite checks in addition to induction. The module was found by enumerating flip sequences, inferring possible AND rows and excluding incompatible local paths. Replay requires only its explicit rows. Only the finite counterexample is needed for the catalog interval.

## Seed and conventions

A row is a conjunction of signed, one-based variable numbers. A negative number negates the variable. The position of bit $j$ in a state integer has weight $2^{j-1}$. In an event word a plus sets the named bit and a minus clears it. Coordinates in consecutive triples are $x_i,a_i,b_i$, with subscripts modulo four. The following block specifies the rows and events for each $i=0,1,2,3$.

```
x_i' = ¬a_(i+2) ∧ ¬b_(i+2)
a_i' = x_i ∧ ¬b_(i+1) ∧ ¬a_(i+2)
b_i' = a_i ∧ ¬x_(i+2)
+x_i, +a_i, −x_(i+2), +b_i, −a_(i−1), −b_(i−1)
```

The checker verifies these 24 steps and all 4096 local graphs directly. It also verifies by reverse breadth-first search that every state has an asynchronous path of at most six steps to this cycle. The first selected coordinate $p=b_0$ flips once each way. It appears only negatively in the rows and is absent from its own row.

## A two-phase module

Positions 1 and 2 are a held input $z$ and readout $w$. Positions 3 through 12, in order, are the pairs $A,B,L,C,D$. For $i\in\{0,1\}$ and $j=1-i$, the rows are

```
A_i' = ¬z ∧ ¬B_j ∧ L_i
B_i' = z ∧ ¬A_i ∧ D_i
L_i' = ¬B_i ∧ ¬L_j
C_i' = ¬L_j ∧ D_i ∧ ¬D_j
D_i' = ¬A_j ∧ ¬D_j
w    = ¬C_0 ∧ ¬C_1
```

For checking, we can temporarily give $w$ its own update row. No internal row reads it. For $z=0$ the stable internal states $S_i$ have exactly $A_i,L_i,C_i,D_i$ high. For $z=1$ the stable states $T_i$ have exactly $B_i,L_j,D_i$ high. In both cases $w=z$. These are all the equilibria with input held. `reachability` checks this and verifies that every clamped state can reach one of them in at most eight single-coordinate updates. Dropping the extra readout steps preserves those paths.

Changing the input forces the following transitions.

```
S_i   +z   −A_i  +B_i  −L_i  +L_j  −C_i   (+w)   T_i
T_i   −z   −B_i  +A_j  −D_i  +D_j  +C_j   (−w)   S_j
```

Substitution in the rows, or `orbit(MODULE, EVENTS, held=True)`, checks that at every intermediate state just the indicated internal bit is unstable. The readout retains its previous value until the fifth internal update, when its formula changes. The parenthesized events are markers for that change. The four stable states in cyclic order, including the held input and the temporary readout, are 1348, 1171, 2696 and 2147.

### Local signs of the module

At every assignment of its bits the module has only positive local cycles, and **every local path from $z$ to $w$ is positive**. `local_test` checks both facts on all 4096 assignments. Here is also a direct argument. An incoming arc of an AND row is present exactly when every other literal in that row is satisfied.

For $z=0$, only $z$ can feed a $B$ row, and the remaining pairs are ordered $L,A,D,C$. For $z=1$, only $z$ can feed an $A$ row, followed by $D,B,L,C$. In either order the only possible internal cycles are the two mutually inhibitory pairs within $L$ or within $D$, each positive.

Consider a simple path from $z$ to $C_i$. We show that its sign is negative.

* If the last arc comes from $L_j$, then $D_i=1,D_j=0$. There are two ways to reach $L_j$, either through $B_j$ directly or through $B_i\to L_i\to L_j$. In the direct case $D_j=0$ forces the preceding edge to be $D_j\to B_j$, so $z=1$. Then $D_j$ can receive only from $D_i$ since $D_i=1$. Reaching $D_i$ would then require $A_j$, and reaching $A_j$ requires $L_j=1$. In that case the signs along $z\to A_j\to D_i\to D_j\to B_j\to L_j$ are $-,-,-,+,-$, with positive product. For the route entering through $B_i$, the edge into $L_i$ requires $L_j=0$. When $z=0$, $B_i$ can only receive positively from $z$. When $z=1$, $L_j=0$ makes $A_j$ unreachable, hence both members of the $D$ pair are unreachable. Then $B_i$ receives positively from $z$ or through two negative edges via $A_i$. Its two negative steps to $L_j$ preserve the positive product. In all cases reaching $L_j$ has positive sign, and the last step to $C_i$ is negative.
* If the last arc comes from the $D$ pair, then $L_j=0$. When $z=1$, $A_j$ is unreachable. Entry to the pair is via $z\to A_i\to D_j$, with sign positive at $D_j$ and negative at $D_i$. When $z=0$ and both members of the $D$ pair are zero, neither $B$ is reachable, giving the same signs. When both members of the $D$ pair are one, neither can receive an external input. With $D_i=0,D_j=1$ no $D$ arc into $C_i$ is active. The remaining case has $z=0,D_i=1,D_j=0$. Entry to the pair must be through $A_j\to D_i$. Since $L_j=0$, $A_j$ can receive only from $L_j$, reached with positive sign as above. This gives negative sign at $D_i$ and positive at $D_j$. The positive arc from $D_i$ or negative arc from $D_j$ into $C_i$ therefore yields a negative path.

Every path to $w$ ends in a negative arc from some $C_i$, giving the assertion.

## Induction by substitution

Take a selected $p$ as in the seed. Set $z=\neg p$. Replace every occurrence of $\neg p$ in the old rows by the two factors $\neg C_0\land\neg C_1$. Add only the ten internal rows, with $z$ replaced by $\neg p$. All these rows are AND rows in distinct variables.

**Local cycles.** Fix an arbitrary enlarged state, including inconsistent intermediate values. Evaluate the old local graph at the old bits with $p$ set to $1-w$. Arcs between old bits in the enlarged graph occur with the same signs in this old graph. An arc leaving the module for an old row requires all other old literals of that row and the other readout factor to be satisfied. Thus the old arc from $p$ is active there, and the corresponding last arc into the virtual readout is active in the module. Every mixed simple cycle must enter through $p$, the only input. Compress its module segment to the old arc from $p$. Its sign is preserved because $p\mapsto z$ is negative, every local $z$-to-$w$ path is positive, and the old literal was negative. The compressed cycle is positive by induction. Cycles confined to the module are positive by the module property. This argument covers every state of every dimension in the family.

**Attractive cycle and period.** At a settled phase the old dynamics is unchanged. After a flip of $p$, all old rows still read the previous value through $w$ for five internal steps. The old row of $p$ does not read $p$ and already agrees with its new bit. Every other old row also agrees with its bit. The forced module sequence therefore has no other outgoing update. Its last step brings the formula $w$ into agreement with the new $z$, and the old cycle resumes. One traversal of the old cycle exchanges the phase index and two traversals restore it. Four input flips insert twenty updates in total, giving $P'=2P+20$ from $P_0=24$. Every old coordinate still moves. Each new coordinate flips once each way in the proposed closed walk. A repeated state in a closed walk with one available update per state would make it a repeated shorter cycle, impossible since the number of rises of $A_0$ is exactly one. Thus the periods are least periods. Choose the new $A_0$ as the next $p$. Its only uses are negative in $B_0,D_1$, so the hypotheses recur.

**Uniqueness.** From any enlarged state, hold the old variables fixed and follow a module path to a stable phase. Then simulate a path of the old network to its cycle, finishing the forced module steps after each update of $p$. Either stable phase over an old cycle state belongs to the lifted cycle because the two traversals exchange phases. Every state can therefore reach this closed cycle, proving it is the unique terminal component. This statement uses existence of a path and makes no fairness assumption about an arbitrary update schedule.

**All dimensions and degree bounds.** In the seed the two rows reading $p$ have sizes two and three. The same holds for $D_1,B_0$ at each substitution. Inlining increases each size by one. The selected bit feeds four new rows, each $C_i$ feeds two old rows, and the other new bits have at most four uses. All other out-degrees are unchanged. To supply $s$ extra dimensions, insert $s$ consecutive copies on the original $b_0$. For one copy, redirect its source's uses to the copy and let the copy read only the source. A local cycle through the copy projects with unchanged sign by suppressing its positive incoming arc. On the orbit a source flip forces exactly the copy update before the old dynamics resumes. From arbitrary states one can first update the copy to agreement, then lift any old path. Each copy adds one step per flip of $b_0$, hence $2\cdot2^r$ steps. A repeated shorter cycle is again impossible by a once-rising coordinate. The degree bounds persist. Finally each event forces the next one, so its bit feeds the next bit in the global interaction graph. The cyclic event word visits all coordinates and proves strong connectivity.

## One short update schedule works from every state

An attempt at coordinate $v$ writes the current value of its row there. If this changes nothing, omit that attempt to recover a legal asynchronous path. The entire sequence below is fixed before the initial state is chosen.

1. Update the $s$ copies on $b_0$ in order from source to last copy. They now agree with $b_0$, which will remain unchanged.
2. Stabilize all $r$ modules using the following recursive sequence, starting with the one attached to the seed. The numbers are local to the module in the order defined above.

       B_0  L_0  A_1  D_0  B_1  L_1  A_0  [child sequence]  D_1  D_0  B_0  L_0  C_1  L_1  C_0
        5    7    4   11    6    8    3                      12   11    5    7   10    8    9

3. Apply the seed sequence below. It is a block rotation of the first 12 letters in darbybailey's desk note 4343, converted to one-based numbering. It omits coordinate 3, namely $b_0$.

       10  11  12  4  12  7  8  9  1  5  6  2

For the induction in step 2, the module input is fixed throughout the recursive call. Before the sole write to $A_0$, the only read of the potentially stale child output is the very first $B_0$ attempt. During the child sequence $A_0$ stays fixed. By induction the child settles and its output then equals $\neg A_0$ for every remaining attempt. The parent does not write $A_0$ again, so all descendants stay settled. At a leaf the output is simply the literal $\neg A_0$ throughout. The finite check in `check_schedules` covers every initial module state and both possible first reads. After the 14 attempts the ten internal bits form a stable phase for the held input. It also checks the seed sequence on all 4096 states. Since $b_0$ stays fixed during step 3, the settled modules continue to agree and the seed follows its unmodified dynamics. All stable phase choices above any seed cycle state occur on the long cycle by the two-traversal argument. The update count is $s+14r+12$.

## Exactness and replay

The script prints the 22 rows and the 68 states in order. It validates signs and variable ranges, checks distinct states, and evaluates the full map at each state including the closing edge. It also checks the orbit recurrence up to 72 coordinates and the optional copies for the first three depths.

For each ordered pair the local graph checker stores two integer bitsets for even and odd sign parity. Bit $x$ always refers to the same state $x$. The arc masks intersect the truth columns of all other literals of the row. Signed Warshall closure composes parities using bitwise intersection at each state and unions alternatives. No walk can combine arcs from different states. Every simple path and simple cycle is covered by the usual induction on the largest intermediate vertex. An odd diagonal would be a negative closed walk and would contain a negative simple cycle. Conversely every negative simple cycle gives an odd diagonal. The program additionally checks that the two signs from any root to a mutually reachable vertex are disjoint, giving a consistent two-colouring in each strongly connected component. Small controls include a negative self-loop and two cycles of opposite signs. All computations use exact integers and finite sets in the Python standard library. There is no rounding error, sampling, external data or search solver in the replay.


### Separate cross-check of the 22-variable witness

As a development check, a second implementation evaluated the full truth table, formed the arcs by flipping one input at a time and comparing the actual output differences, and used Tarjan components with signed two-colouring. It found 79,691,776 arcs across all 4,194,304 states and 88,405,568 components, including 2,832,896 cyclic components. Every component passed the sign test. Following the full map from 1380413 gave least period 68 with all 22 bits moving. Reverse breadth-first search from the cycle reached all 4,194,304 states. The maximum of their shortest asynchronous distances was 12. The fixed 26-attempt schedule above reached the cycle from all 4,194,304 initial states. These development counts are independent checks only. The submitted interval rests entirely on the self-contained replay above.
