# A height-19 tanglegram with minimum crossing number 68,718,618,688

For two perfect binary trees on 524,288 leaves and the matching specified below, the minimum over all layouts is **68,718,618,688**. Thus the unrestricted maximum satisfies $\gamma(524288)\ge 68718618688$. Its exact value remains open. The [problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) gives the [Czabarka, Liu and Szekely construction](https://arxiv.org/abs/2307.04309) as the power-of-two benchmark. At this size it gives 68,716,855,296. The gain over that benchmark is 1,763,392.

The prefix construction and decomposition build on #260, #294 and #965. Related switching optimizations appear in #513 and #615. This instance uses a signed eight-group block, two coupled Walsh spectrum lists and a common 32 by 32 matrix obtained by deleting four cells of a Latin square graph from each index set. No earlier numerical certificate is needed to run this one.

## Replay

Run python -I run.py with assertions enabled. All arithmetic is exact, with Python integers and no external packages. The first ten lines give switching scores. The penultimate line specifies both trees, the matching and an attaining layout. The final interval measures the minimum for this tanglegram.

The encoded fields are base64 of zlib-compressed bytes, with bits read least significant first within each byte. Ignore padding after the indicated length.

* Both trees have nodes 0 through 2n-2 in breadth-first order. Node 0 is the root, node 1 has parent 0. The 2n-3 bits of parents_delta are successive increments of the parent index for nodes 2 through 2n-2. Thus the parent of i is floor((i-1)/2). The leaves in order have labels 0 through n-1.
* Each of left_flips and right_flips has n-1 bits in internal node order. One exchanges the children.
* Each of the ten matching_prefix streams has n/2 bits. Stream m is a row-major table of dimensions $2^m$ by $2^{18-m}$. Bit b denotes sign $(-1)^b$. The following rule decodes each match.

## Reduction to independent sign matrices

Read leaf labels as 19 bits, most significant first. Generate the right label y from left label x in order of increasing t from 0 to 18. Put k = 18-t. Let u and v denote the integers given by the first k bits of x and first t bits of y. Set $y_t=x_k\oplus b$, using row u and column v in table min(k,t) if k is at most t, and row v and column u otherwise. For each k the same rule recovers the next left bit given y and the earlier left bits. The program also verifies the permutation explicitly.

For any fixed left prefix of length a and right prefix of length 19-a there is one match. Indeed the right prefix recovers the remaining left bits in increasing order, and the forward rule then gives the remaining right bits. Shorter combined prefixes of length s therefore contain $2^{19-s}$ matches.

At a pair of internal nodes of depths k and t, let $N_{ij}$ count matches using child i and child j. For pairs having exactly those two lowest common ancestors, the number agreeing in the two original orders minus the number disagreeing is $N_{00}N_{11}-N_{01}N_{10}$. Flipping either node changes its sign. If k+t is below 18 the four counts coincide. Above 18 there is at most one match. At equality there are two, one in each child on each side, and the determinant is exactly the table sign.

Every pair of distinct matches contributes once. Each depth participates in only one nonzero block, so the layout signs are independent across blocks. Transposition preserves the maximum sign score $B(A)=\max_{s_i=\pm1}\sum_j |\sum_i s_i A_{ij}|$, since the column signs may be optimized separately. The crossing minimum is half the difference between the number of unordered pairs and the sum of these maxima. The scores in increasing m are

    262144  131072  98304  71680  51520  38048  27104  24576  16384  12288

All occur twice except the last. The deficit from half the number of pairs is 726,976. A separate traversal counts inversions of the actual attaining layout by a Fenwick tree.

## Exact optimization of the ten tables

For one through eight rows the columns run uniformly through all signs up to global negation. Thus every row choice gives the same score. For r even the mean absolute column sum is $r\binom r{r/2}/2^r$ by summing the binomial probabilities, and for one row it is one. For 16 rows the columns run through all choices up to global sign with product +1 on rows 1 through 7 together with row 15 (zero-based). Multiplication by row signs either preserves this set or gives the opposite product class. The program tries one representative of each.

### 32 rows

The exact entries are given by entry, using eight groups of four rows. Each column is indexed by t in 0 through 63 and seven sign bits. For each t these bits independently negate the first seven groups. The last group has a tag that reverses its last row for odd t. Summing absolute values over all eight independent signs and dividing by two is equivalent, by simultaneous negation.

For each group, try all 16 row settings and retain the vectors of 64 absolute contributions at zero sign bits. Only magnitudes 0, 2, 4 occur. Each of the first seven groups has five profiles and the last has eight. There are 625,000 combinations. For the first seven groups, every profile containing a 2 is constant 2. The code checks this and keeps a bit mask for each possible count of contributions equal to 4. For the last group it splits each mask by the three possible values. Given f contributions of 2 and h of 4, price sums the absolute total by the two binomial distributions, multiplying the mean by 128. Every division is checked. The full maximum is 38,048.

### 64 rows

Write $H_d$ for the Walsh matrix of order d with entries given by the parity of the bitwise inner product. Split the rows into two groups of 32. Take all pairs of columns of $H_{32}$ independently in the two groups and both relative signs. A second batch reverses row zero within each group. For a given pair of row settings, let a,b be the absolute Walsh spectra in their respective groups. The first batch contributes $2\sum_{ij}\max(a_i,b_j)$ by the identity $|x+y|+|x-y|=2\max(|x|,|y|)$. The second uses the spectra after the two reversals. Thus we need the joint list of the two sorted spectra per group.

Within one group split the signs into halves u,v of length 16. A common signed Walsh character on these halves permutes frequencies and possibly negates the spectra, also after the reversal. This normalizes u at zero and the four basis vectors to +1. Negating v exchanges the two output halves, so take v positive at zero. Common permutations of the four bit coordinates preserve all these conditions and fix zero. Retain a lexicographically minimal signed spectrum for u under these permutations, while allowing all normalized v.

At each frequency with signed u coefficient x and absolute v coefficient y, the two absolute outputs are $|x|+y$ and $||x|-y|$. Reversing the normalized first sign replaces x by x-2. Enumerating these pairs gives 156 joint profiles with 40 individual spectra. Checking every pair of joint profiles gives 27,104. Keeping the same profile choice across the two batches is essential.

### 128, 256 and 512 rows

On the 36 cells of the cyclic Latin square of order six, put -1 between distinct cells sharing a row, column or symbol, and +1 elsewhere. The program verifies orthogonality of all 36 rows. Delete indices 0,3,18,21 from both sides to obtain M. Zero extension followed by orthogonal transformation scaled by six and restriction shows that M has Euclidean operator norm at most six. The vector w in latin attains it with all output magnitudes six.

For 128 and 512 rows use $M\otimes H_{q^2}$ with q equal to 2 and 4 respectively. For 256 rows use $H_{256}$ alone with q equal to 16. In each case repeat the square block horizontally to the required width c. The square operator norm is at most 6q in the tensor case and q otherwise, by Walsh orthogonality and the bound just proved. Cauchy-Schwarz gives a switching score at most c times that norm bound. Equality follows by taking the tensor of w with the Walsh sign pattern $(-1)^{a\cdot b}$ on pairs of q-valued indices, or that pattern alone. Its Walsh coefficients all have magnitude q by summing over b first. The program checks the attaining row and column choices directly for every table.
