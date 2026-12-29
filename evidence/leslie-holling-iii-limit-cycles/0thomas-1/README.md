# Five hyperbolic limit cycles in one Leslie–Holling III system

Run `python3 -I run.py` with assertions enabled. Only standard Python is needed. The output [5,5] counts the five certificates, giving a lower bound of five on the total. Two of these orbits attract. This improves the four-cycle lower bound of Dai, Zhao and Sang (arXiv:1806.04401).

## Exact parameters and field

Set r = h_model = 1, K = 100, A = 0.483192065, B = 1.049153416, s = 0.99022810793. Use a = 100/(AB), b = −0.99 − 1/A − 1/B and m = 0.99a(1−A/100)(1−B/100). All decimals are exact.

Let D = 1 + bx + ax². In coordinates (x,z) with z = 1 − y/x, multiply the original field by xD, then by h/x where h = AB/25 is the step. Both factors are positive since b² < 4a and every box has x > 0 and z < 1. Write

    M = hmx²,   W = hsD,   R = M − W,   P = h(1 − x/100)D − M,
    F = x(P + Mz),   G = (1 − z)(P + Rz).

Integrate (F,G) for unit steps. P vanishes at A, 1 and B.

## Error bounds

For each step `jet` computes degree 40 polynomials X/S and Z/S with integer arrays and S = 10⁸⁰. Convolutions give all coefficients of the vector field minus their derivative through degree 160, with denominator L S⁴. L clears the field coefficients. Sums of absolute residual coefficients rx and rz bound the full defect on [0,1], including all rounding and truncation.

Use the Euclidean norm of (Δx, Δz/w). On changing the positive weight from w to W_new, multiply the radius by max(1,w/W_new). The choice of weight affects only sharpness. Enlarge the coefficient-sign polynomial ranges by trial radii r and wr. For the Jacobian J on this box, `lam` bounds the top eigenvalue of the symmetric part after scaling, using the larger diagonal bound plus |w J₁₂ + J₂₁/w|/2. Hence the error norm has upper derivative at most lam times itself plus rx + rz/w. For the entire step the new bound is (old error + rx + rz/w) exp(lam), rounded up using exp(lam) ≤ (1−c)⁻³² with c ≥ lam/32. The strict check e < r closes the enclosure by first exit.

The trace is xP′ + R + (3M−2R)z. Its primitive on the approximating polynomial is T/S. The error on any partial step is at most e times the bound on |trace_x| + w |trace_z| plus 2 len(T)/S for rounding primitive coefficients and Horner evaluation.

## Returns and stability

Each diagonal bracket has radius 10⁻²⁴. Test each endpoint and the entire bracket. Whenever z can vanish, G has strict sign throughout the step. Step ends exclude zero. Thus every start leaves downward, crosses upward once, then downward. At the estimated crossing time, Horner error for an array X is at most len(X)/S. Dividing the bound on |z| by min |G| bounds the time error dt. Include dt times the bounds on |F| and |trace| for x and the integral.

The first return is continuous and its displacement has opposite signs at the two ends. Each bracket gives a periodic orbit. Each has only one downward diagonal hit per turn, so they are distinct. At a fixed point the integrated trace is the log transverse multiplier by Liouville’s formula. The strict signs are +,+,−,+,−, proving isolation and stability types. By the two diagonal hits and Jordan separation, the first encloses A alone and the other four enclose all three equilibria.
