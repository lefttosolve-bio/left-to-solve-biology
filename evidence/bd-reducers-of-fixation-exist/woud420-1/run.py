"""Exact all-fitness fixation inequalities on three larger weighted joins."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd
import json


@dataclass(frozen=True)
class Family:
    independent: int
    clique: int
    weight: Q

    @property
    def vertices(self):
        return self.independent + self.clique

    def scaled_transitions(self, state, fitness):
        a, b, w = self.independent, self.clique, self.weight
        i, j = state
        # Multiply the rates by b times the clique degree and by w's denominator.
        outer_to_inner = a*w.denominator+(b-1)*w.numerator
        inner_to_outer = b*w.denominator
        inner_to_inner = b*w.numerator
        return (
            ((i+1,j), fitness*(a-i)*j*inner_to_outer),
            ((i,j+1), fitness*(b-j)*(i*outer_to_inner+j*inner_to_inner)),
            ((i-1,j), i*(b-j)*inner_to_outer),
            ((i,j-1), j*((a-i)*outer_to_inner+(b-j)*inner_to_inner)),
        )

    def quotient(self):
        a, b, w = self.independent, self.clique, self.weight
        n = self.vertices
        weights = [[0 if x==y or max(x,y)<a else w if min(x,y)>=a else 1 for y in range(n)]
                   for x in range(n)]
        degree = [sum(row) for row in weights]
        scale = b*(a*w.denominator+(b-1)*w.numerator)
        for fitness in (1,2):
            for i,j in product(range(a+1),range(b+1)):
                is_mutant = [k<i for k in range(a)] + [k<j for k in range(b)]
                seen = {}
                for parent,child in product(range(n),repeat=2):
                    edge = weights[parent][child]
                    if not edge or is_mutant[parent]==is_mutant[child]:
                        continue
                    change = int(is_mutant[parent])-int(is_mutant[child])
                    dest = (i+change,j) if child<a else (i,j+change)
                    rate = Q(scale*edge,degree[parent])*(fitness if is_mutant[parent] else 1)
                    seen[dest] = seen.get(dest,0)+rate
                assert seen=={dest:rate for dest,rate in self.scaled_transitions((i,j),fitness) if rate}
        return [(i,j) for i,j in product(range(a+1),range(b+1)) if (i,j) not in ((0,0),(a,b))]


def determinant(matrix):
    """The Bareiss recurrence with row swaps and exact divisions."""
    rows = [row.copy() for row in matrix]
    sign = previous = 1
    for k in range(len(rows)-1):
        if not rows[k][k]:
            idx = next((i for i in range(k+1,len(rows)) if rows[i][k]),None)
            if idx is None:
                return 0
            rows[k],rows[idx] = rows[idx],rows[k]
            sign = -sign
        row = rows[k]
        pivot = row[k]
        for target in rows[k+1:]:
            mult = target[k]
            for j in range(k+1,len(rows)):
                value = pivot*target[j]-mult*row[j]
                target[j],rem = divmod(value,previous)
                assert rem==0
        previous = pivot
    return sign*rows[-1][-1]


def determinants(graph, states, index, fitness):
    matrix = [[0]*len(states) for _ in states]
    rhs = [0]*len(states)
    fixed = graph.independent,graph.clique
    for k,state in enumerate(states):
        for dest,rate in graph.scaled_transitions(state,fitness):
            if not rate:
                continue
            matrix[k][k] += rate
            if dest==fixed:
                rhs[k] += rate
            elif dest!=(0,0):
                matrix[k][index[dest]] -= rate
    original = determinant(matrix)
    weighted = 0
    for state,multiplicity in (((1,0),graph.independent),((0,1),graph.clique)):
        column = index[state]
        values = [row[column] for row in matrix]
        for row,value in zip(matrix,rhs):
            row[column] = value
        weighted += multiplicity*determinant(matrix)
        for row,value in zip(matrix,values):
            row[column] = value
    return original,weighted


def interpolate(values):
    """Newton forward interpolation on consecutive integer nodes starting at zero."""
    coefficients = [Q(0)]*len(values)
    differences = list(values)
    basis = [1]
    for k in range(len(values)):
        coeff = Q(differences[0],factorial(k))
        for i,value in enumerate(basis):
            coefficients[i] += coeff*value
        basis = [x-k*y for x,y in zip([0]+basis,basis+[0])]
        differences = [right-left for left,right in zip(differences,differences[1:])]
    assert all(c.denominator==1 for c in coefficients)
    return list(map(int,coefficients))


def divide_at_neutral(poly):
    quotient = [0]*(len(poly)-1)
    running = 0
    for i in range(len(quotient)-1,-1,-1):
        running += poly[i+1]
        quotient[i] = running
    assert poly[0]+running==0
    return quotient


def strictly_positive(poly):
    return all(value>=0 for value in poly) and any(value>0 for value in poly)


def certify(graph):
    states = graph.quotient()
    index = {state:k for k,state in enumerate(states)}
    samples = [determinants(graph,states,index,r) for r in range(len(states)+1)]
    denom,num = map(interpolate,zip(*samples))
    assert sum(denom)==sum(num) and strictly_positive(denom)

    n = graph.vertices
    gap = [0]*(len(denom)+n-1)
    for i,(d,s) in enumerate(zip(denom,num)):
        gap[i+n-1] += n*d
        for j in range(n):
            gap[i+j] -= s
    quotient = divide_at_neutral(divide_at_neutral(gap))
    while not quotient[-1]:
        quotient.pop()
    degree = len(quotient)-1
    lower = [sum(quotient[i]*comb(degree-i,k-i) for i in range(k+1)) for k in range(degree+1)]
    upper = [sum(quotient[i]*comb(i,k) for i in range(k,degree+1)) for k in range(degree+1)]
    assert strictly_positive(lower) and strictly_positive(upper)

    denominator = [n*x for x in denom]
    content = gcd(*num,*denominator)
    return {
        "independent": graph.independent,
        "clique": graph.clique,
        "weight": str(graph.weight),
        "fixation_numerator_ascending": [x//content for x in num],
        "fixation_denominator_ascending": [x//content for x in denominator],
    }


def verify_tangency_identity():
    # For a=2 the numerator has degrees at most 7 in b and 4 in w.
    a = 2
    for b,w in product(range(8),range(5)):
        d = a+(b-1)*w
        l = a*d+b*w
        t = l*(d+b*b)-a*b*(b-1)*d
        u = 2*l*b*b+b**3*(b-1)+(a-1)*d*l
        numerator = a*d*u*(2*l+b*(b-1)*w)+b**3*(b-1)*w*t-(a+b-1)*(a*d+b*b)*l*t
        quadratic = -4*(b-2)*(b*b-b+2)+(8*b**3-22*b*b+32*b-16)*w-4*(b-1)**3*w*w
        assert numerator==(d-b)*l*quadratic
    for b in range(7):
        q0 = -4*(b-2)*(b*b-b+2)
        q1 = 8*b**3-22*b*b+32*b-16
        q2 = -4*(b-1)**3
        assert q1*q1-4*q0*q2==4*b**4*(8*b-7)


if __name__ == "__main__":
    verify_tangency_identity()
    for graph in (Family(3,9,Q(3)),Family(7,12,Q(203,473)),Family(4,16,Q(4))):
        print(json.dumps(certify(graph)),flush=True)
    print(json.dumps({"interval": ["1","1"]}))
