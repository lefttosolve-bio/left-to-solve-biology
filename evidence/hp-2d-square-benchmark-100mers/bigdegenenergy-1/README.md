# Exact S85 optimality bound

Credit: @bigdegenenergy.

This takes the optimality route in the question. The stated Lesh–Mitzenmacher–Whitesides record for S85 is 53 non-bonded H–H contacts (energy −53). Rather than claim a better fold, this certificate proves that no fold can beat that record. The reported interval encloses the certified upper bound on contacts, which matches the known attainable score stated in the problem.

Let h be the number of H residues and b the number of consecutive H–H pairs in the given sequence. Self-avoidance gives h distinct lattice sites occupied by H. If these sites occupy r rows and c columns, then h ≤ rc. A row containing k H sites has at most k−1 horizontal H–H adjacencies: only neighboring entries in its sorted list of H positions could be lattice neighbors. Summation over occupied rows bounds horizontal adjacencies by h−r. The same argument for columns gives at most h−c vertical adjacencies. These counts include the b chain bonds, each of which is a distinct adjacency and is excluded from the contact count. Thus C ≤ 2h−r−c−b. Since (r+c)^2 ≥ 4rc ≥ 4h, we may replace r+c by ceil(sqrt(4h)) in this upper bound. For the literal S85 input, h=59 and b=49, so the bound is 118−16−49=53 and every fold has E ≥ −53.

The standalone Python script scans the literal sequence and calculates the ceiling using integer square root and an exact integer comparison. It takes linear time in the sequence length for the scan, with constant auxiliary space for an already stored sequence. For this input the calculation takes well under a second on one CPU; there is no search or floating-point arithmetic.
