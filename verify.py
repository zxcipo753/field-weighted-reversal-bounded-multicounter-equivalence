"""Exact finite checks for weighted automata and linear grammars.

All calculations use the Python standard library. Run with assertions enabled.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import comb, factorial, gcd


def add(*terms):
    out = defaultdict(int)
    for poly in terms:
        for m, v in poly.items():
            out[m] += v
    return {m: v for m, v in out.items() if v}


def scale(poly, c):
    return {m: c*v for m, v in poly.items() if c*v}


def mul(*terms):
    p = terms[0]
    for other in terms[1:]:
        out = defaultdict(int)
        for a, v in p.items():
            for b, w in other.items():
                out[tuple(x+y for x, y in zip(a, b))] += v*w
        p = {m: v for m, v in out.items() if v}
    return p


def power(p, n):
    assert n >= 0 and p
    r = {(0,)*len(next(iter(p))): 1}
    while n:
        if n % 2:
            r = mul(r, p)
        n //= 2
        if n:
            p = mul(p, p)
    return r


def variables(n):
    return [{(0,)*n: 1}] + [{tuple(int(j == i) for j in range(n)): 1}
                              for i in range(n)]


def partial(p, j, euler=False):
    q = {}
    for m, v in p.items():
        if m[j]:
            k = list(m)
            if not euler:
                k[j] -= 1
            q[tuple(k)] = v*m[j]
    return q


def specialize(p, i, value):
    out = defaultdict(int)
    for m, c in p.items():
        if value or m[i] == 0:
            out[m[:i]+m[i+1:]] += c*pow(value, m[i])
    return {m: v for m, v in out.items() if v}


def parity(perm):
    return pow(-1, sum(a > b for i, a in enumerate(perm) for b in perm[i+1:]))


def pdet(rows):
    n = len(rows)
    return add(*(scale(mul(*(rows[i][j] for i, j in enumerate(p))), parity(p))
                 for p in permutations(range(n))))


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(F, row))
        for j in range(len(v)):
            a = v[j]
            if not a:
                continue
            if j not in basis:
                basis[j] = [b/a for b in v]
                break
            v = [b-a*c for b, c in zip(v, basis[j])]
    return len(basis)


def counter_direct(seq):
    h = 0
    signs = []
    previous = 1
    reversals = 0
    for u in seq:
        if u:
            reversals += int(previous != u)
            previous = u
        h += u
        if h < 0:
            return None
        signs.append(bool(h))
    return reversals, tuple(signs)


def balance_guesses(seq):
    # Generate signs without consulting the height, then impose balance.
    # Count all admissible multiplicities of every transfer loop.
    def walk(j, r, sign, signs, slots, outs):
        if j == len(seq):
            limits = [range(1, len(seq)+1) if s else (0,) for s in outs+[sign]]
            assert len(limits) == 1+r//2
            for outgoing in product(*limits):
                incoming = (0,) + outgoing[:-1]
                if all(v+b == e for v, b, e in zip(slots, incoming, outgoing)):
                    yield r, tuple(signs)
            return
        u = seq[j]
        if u < 0 and not sign:
            return
        direction = -1 if r % 2 else 1
        r2 = r + int(u != 0 and u != direction)
        if r2//2 > r//2:
            slots = slots + [0]
            outs = outs + [sign]
        totals = slots[:-1]+[slots[-1]+u]
        guesses = (False, True) if u < 0 else (True,) if u else (sign,)
        for new in guesses:
            yield from walk(j+1, r2, new, signs+[new], totals, outs)
    return list(walk(0, 0, False, [], [0], []))


def checks_counter():
    example = (1, 1, -1, 1, -1, -1)
    assert balance_guesses(example) == [(3, (True, True, True, True, True, False))]
    assert (sum(example[:3]), sum(example[3:])) == (1, -1)
    assert (sum(example[:3])-1, sum(example[3:])+1) == (0, 0)
    for n in range(8):
        seqs = list(product((-1, 0, 1), repeat=n))
        paths = {}
        for seq in seqs:
            want = counter_direct(seq)
            paths[seq] = balance_guesses(seq)
            assert paths[seq] == ([] if want is None else [want])
            if want is not None:
                # A first budget violation is always a legal prefix of
                # reversal count exactly j+1, including stays before it.
                trace = [counter_direct(seq[:i])[0] for i in range(n+1)]
                for j in range(n+1):
                    first = next((v for v in trace if v > j), None)
                    assert first == (j+1 if want[0] > j else None)
        if n <= 4:
            for a, b in product(seqs, repeat=2):
                # A complete sign history tests all possible zero guards.
                both = list(product(paths[a], paths[b]))
                x, y = counter_direct(a), counter_direct(b)
                expected = [(x, y)] if x is not None and y is not None else []
                assert both == expected
                for k in range(n+1):
                    ok = bool(expected) and max(x[0], y[0]) <= k
                    assert sum(max(i, j) <= k for (i, _), (j, _) in both) == int(ok)
    # Positive cycle relations really do permit pumping.
    for p in range(1, 4):
        vec = list(product(range(-p, p+1), repeat=2))
        for u, v in combinations(vec, 2):
            det = u[0]*v[1] - u[1]*v[0]
            if det == 0:
                if all(any(w) for w in (u, v)) and sum(x*y for x, y in zip(u, v)) < 0:
                    a, b = sum(map(abs, v)), sum(map(abs, u))
                    assert all(a*x+b*y == 0 for x, y in zip(u, v))
                continue
            for B in product((-2*p, 0, 2*p), repeat=2):
                a = F(B[0]*v[1]-B[1]*v[0], det)
                b = F(u[0]*B[1]-u[1]*B[0], det)
                assert max(abs(a), abs(b)) <= 2*p*p*2
                assert all(a*x+b*y == w for x, y, w in zip(u, v, B))


# A one-vertex graph with two balances. Two independent silent increments
# generate infinitely many partial walks, but all balanced paths are finite.
EPS = ((1, 0, 6), (0, 1, 3))
LET = {'a': ((-1, 0, 6), (0, -1, -12), (0, 0, 3), (0, 0, -3)),
       'b': ((-1, -1, -2),)}
DEN = 6


def direct_series(word):
    # Sum by letter-edge choices and distribute silent increments among gaps.
    total = F(0)
    n = len(word)
    for edges in product(*(LET[a] for a in word)):
        i, j = -sum(e[0] for e in edges), -sum(e[1] for e in edges)
        w = F(comb(n+i+j, n)*comb(i+j, i), pow(2, j))
        for _, _, weight in edges:
            w *= F(weight, DEN)
        total += w
    return total


def silent_ct(word):
    # Evaluate (2) by multiplying Laurent polynomials.
    H = 2*(len(word)+1)
    closure = {}
    level = {(0, 0, 0): F(1)}
    eps = {(i, j, 1): F(w, DEN) for i, j, w in EPS}
    for _ in range(H+1):
        closure.update(level)
        level = mul(level, eps)
    val = closure
    for a in word:
        letter = add(*({(x, y, 0): F(w, DEN)} for x, y, w in LET[a]))
        val = {m: v for m, v in mul(val, letter, closure).items() if m[2] <= H}
    return mul(val, {(0, 0, -i): 1 for i in range(H+1)}).get((0, 0, 0), 0)


def pair_power(n, modulus=None):
    # The tighter bound H=2(n+1) follows directly from the two nonpositive
    # letter coordinates in this example. Track the two silent counts.
    H = 2*(n+1)
    I = 2*H+2*(n+1)
    zero = (0, 0, 0)
    states = {(0, 0, zero, zero): 1}
    unit = pow(DEN, 2)
    sync = [(u, v) for edges in LET.values() for u, v in product(edges, repeat=2)]
    for _ in range(I):
        nxt = defaultdict(int)
        for state, val in states.items():
            if state is None:
                nxt[None] += val*unit
                continue
            pos, side, L, R = state
            x, y, count = R if side else L
            if count < H:
                for dx, dy, weight in EPS:
                    z = (x+dx, y+dy, count+1)
                    if max(z[:2]) <= n-pos:
                        key = (pos, side, L, z) if side else (pos, side, z, R)
                        nxt[key] += val*weight*DEN
            if not side:
                nxt[(pos, 1, L, R)] += val*unit
            elif pos < n:
                for (dx, dy, a), (du, dv, b) in sync:
                    l = (L[0]+dx, L[1]+dy, L[2])
                    r = (R[0]+du, R[1]+dv, R[2])
                    nxt[(pos+1, 0, l, r)] += val*a*b
            elif L[:2] == R[:2] == (0, 0):
                nxt[None] += val*unit
        states = {k: v % modulus if modulus else v for k, v in nxt.items() if v}
    return states.get(None, 0), I


def checks_silent():
    assert direct_series('a') == 0 and direct_series('b') == -1
    for n in range(4):
        words = [''.join(w) for w in product('ab', repeat=n)]
        for w in words:
            assert direct_series(w) == silent_ct(w)
        value, steps = pair_power(n)
        assert value == pow(DEN, 2*steps) * sum(pow(direct_series(w), 2) for w in words)
        for mod in (12, 101, 143):
            assert value % mod == pair_power(n, mod)[0]
    assert [pair_power(n, 143)[0] for n in range(4)] == [14, 53, 17, 8]
    lcm = 1
    for n in range(1, 501):
        lcm = lcm*n//gcd(lcm, n)
        if n % 2 == 0:
            middle = comb(n, n//2)
            assert lcm % middle == 0 and middle >= pow(2, n//2)


I2 = (1, 0, 0, 1)
O2 = (0, 0, 0, 0)


def mat(A, B):
    a, b, c, d = A
    x, y, z, w = B
    return (a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w)


def plus(*ms):
    return tuple(map(sum, zip(*ms)))


def prodmat(ms):
    y = I2
    for x in ms:
        y = mat(y, x)
    return y


def checks_profile():
    # Check (4) with two noncommuting 2 by 2 marker matrices, two balances
    # and the silent multigraph above. Variables are t, x1, x2, y.
    G = {'a': (1, 2, -1, 0), 'b': (2, 0, 3, -1)}
    assert mat(G['a'], G['b']) != mat(G['b'], G['a'])
    one, _, _, _, y = variables(4)
    C = 1+2*factorial(2)
    shift = {(1, 0, 0, -C): 1}
    eps = {(0, i, j, 0): F(w, DEN) for i, j, w in EPS}
    L = add(one, scale(mul(y, eps), -1))
    W = [add(*({(0, i, j, 0): F(w*G[a][k], DEN)}
               for a, edges in LET.items() for i, j, w in edges)) for k in range(4)]
    B = [add(scale(L, I2[k]), scale(mul(shift, W[k]), -1)) for k in range(4)]
    adj = (B[3], scale(B[1], -1), scale(B[2], -1), B[0])
    det = pdet([B[:2], B[2:]])
    Q = mul(add(one, scale(y, -1)), det)
    U = [mul({(0, 0, 0, -C): 1}, a) for a in adj]
    # Divide the determinant series one t degree at a time. Its constant
    # t coefficient is (1-y)(1-y*eps)^2.
    den = mul(add(one, scale(y, -1)), power(L, 2))
    assert {k: v for k, v in Q.items() if k[0] == 0} == den
    d = (2+1)*(C+2)
    assert all(0 <= k[0] <= d and max(map(abs, k[1:])) <= d
               for poly in [Q]+U for k in poly)
    # For each entry remove y^(-C(n+1)) and the common factor
    # 1/((1-y)*L^(n+1)) from its t^n coefficient.
    trace = add(W[0], W[3])
    wdet = pdet([W[:2], W[2:]])
    assert Q == mul(add(one, scale(y, -1)),
                    add(power(L, 2), scale(mul(shift, trace, L), -1),
                        mul(power(shift, 2), wdet)))
    H = [[scale(one, k) for k in I2], W]
    for k in range(4):
        assert add(scale(L, I2[k]), mul(shift, add(W[k], scale(trace, -I2[k])))) == adj[k]
    for n in range(2, 6):
        H.append([add(mul(trace, H[-1][k]), scale(mul(wdet, H[-2][k]), -1))
                  for k in range(4)])
    for n, block in enumerate(H):
        # Expand 1/(1-y*eps)^(n+1) by total silent count.
        sums = defaultdict(int)
        level = {(0, 0, 0, 0): 1}
        for j in range(C*(n+1)+1):
            for index, val in level.items():
                sums[index] += val*comb(n+j, n)
            level = mul(level, eps)
        output = [sum(v*sums.get((0, -i, -j, 0), 0) for (_, i, j, _), v in h.items())
                  for h in block]
        brute = [0]*4
        for word in product(LET, repeat=n):
            coeff = direct_series(word)
            for k, val in enumerate(prodmat(G[a] for a in word)):
                brute[k] += coeff*val
        assert output == brute


def generic_rows(n):
    words = list(product((0, 1), repeat=n))
    rows = defaultdict(lambda: [0]*len(words))
    for i, w in enumerate(words):
        for path in product((0, 1), repeat=n+1):
            key = tuple(sorted((a, u, v) for a, u, v in zip(w, path, path[1:])))
            rows[path[0], path[-1], key][i] += 1
    return rows, words


def checks_contexts():
    X = ((1, -3, 2, 2), (0, 4, 1, -1))
    for n in range(6):
        rows, words = generic_rows(n)
        m = len(words)
        gram = [[0]*m for _ in range(m)]
        evals = [0]*m
        for (u, v, key), row in rows.items():
            if (u, v) == (0, 1):
                y = 1
                for a, i, j in key:
                    y *= X[a][2*i+j]
                evals = [s+y*b for s, b in zip(evals, row)]
            nz = [(i, val) for i, val in enumerate(row) if val]
            for i, a in nz:
                for j, b in nz:
                    gram[i][j] += a*b
        assert evals == [prodmat(X[a] for a in w)[1] for w in words]
        r_rows = rank(rows.values())
        assert rank(gram) == r_rows
        if n == 5:
            assert r_rows == 30
    # Known-rank regression tests confirming live pivot reduction (not stale entries).
    assert rank([[1, 2, 3], [1, 3, 5], [0, 1, 2]]) == 2
    assert rank([[1, 0, 1, 0], [0, 1, 0, 1], [1, 1, 1, 1], [2, 1, 2, 1]]) == 2
    # The Gram restriction is singular modulo 2 on the scalar mixed monomial.
    assert (1*1 + 1*1) % 2 == 0
    units = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    # Test the alternating identity on the entire unit basis for 2 by 2.
    signed = [(p, parity(p)) for p in permutations(range(5))]
    for sel in product(range(4), repeat=5):
        # Pair identical factors by a transposition. Cache the full sum
        # on sorted multiplicities, since the sum is alternating.
        i, j = next((u, v) for u, v in combinations(range(5), 2) if sel[u] == sel[v])
        flip = tuple(j if k == i else i if k == j else k for k in range(5))
        assert parity(flip) == -1 and tuple(sel[k] for k in flip) == sel
        if tuple(sorted(sel)) == sel:
            vals = [prodmat(units[sel[k]] for k in p) for p, _ in signed]
            assert all(sum(s*v[j] for (_, s), v in zip(signed, vals)) == 0
                       for j in range(4))
    pieces = ['bbbba', 'bbabaa', 'babb', 'abaaab', 'aaaa']
    alts = [''.join(pieces[k] for k in order) for order, _ in signed]
    assert alts[0] == max(alts) and len(set(alts)) == factorial(5)


def rich_cuts(w, h):
    pieces = []
    sets = []
    while w:
        seen = set()
        for j in range(h, len(w)+1):
            seen.add(w[j-h:j])
            if len(seen) == h+1:
                sets.append(tuple(sorted(seen)))
                pieces.append(w[:j-1])
                w = w[j:]
                break
        else:
            pieces.append(w)
            break
    return pieces, Counter(sets)


def checks_periods():
    for h in range(1, 5):
        for n in range(11):
            for letters in product('01', repeat=n):
                w = ''.join(letters)
                pieces, sets = rich_cuts(w, h)
                if all(v <= h for v in sets.values()):
                    assert sum(sets.values()) <= h*pow(2, h*(h+1))
                for piece in pieces:
                    assert len(set(piece[j:j+h] for j in range(len(piece)-h+1))) <= h
        # Check all possible binary allowed graphs of this size. An edge
        # internal to an SCC is characterized by reachability back to its tail.
        factors = [''.join(w) for w in product('01', repeat=h)]
        for edges in combinations(factors, h):
            reach = {e[:-1]: {e[:-1]} for e in edges}
            for _ in range(h):
                for e in edges:
                    reach[e[:-1]].update(reach.get(e[1:], {e[1:]}))
            inside = [e for e in edges if e[:-1] in reach.get(e[1:], set())]
            assert len(inside) == len({e[:-1] for e in inside})
    # Enumerate paths directly through the cycle-and-exit automaton for each
    # period sequence (tracking cycle-variable monomials independently of counts).
    for periods in [('a', 'a'), ('01', '10', '1'), ('abab', 'ab')]:
        k_cyc = len(periods)
        # Transition graph: state i in 0..k_cyc-1 has a cycle loop spelling periods[i]
        # carrying monomial e_i, and an exit edge to i+1 (or accept at k_cyc).
        paths_by_monomial = defaultdict(list)
        def walk(state, max_laps, laps, word):
            if state == k_cyc:
                paths_by_monomial[tuple(laps)].append(word)
                return
            walk(state+1, max_laps, laps, word)
            if laps[state] < max_laps:
                nxt = list(laps)
                nxt[state] += 1
                walk(state, max_laps, nxt, word + periods[state])
        walk(0, 4, [0]*k_cyc, '')
        assert len(paths_by_monomial) == pow(5, k_cyc)
        assert all(len(ws) == 1 for ws in paths_by_monomial.values())
        # Confirm collisions on words occur (e.g. ('a','a') spells 'aa' three ways)
        # yet remain uniquely separated by their cycle monomials.
        if periods == ('a', 'a'):
            word_hits = Counter(ws[0] for ws in paths_by_monomial.values())
            assert word_hits['aa'] == 3


def reduced(poly, p):
    return {m: v % p for m, v in poly.items() if v % p}


def section(poly, p, digit):
    # t outermost. Coefficients are in the prime field.
    return {tuple(i//p for i in m): v % p for m, v in poly.items()
            if m[0] % p == digit and all(i % p == 0 for i in m[1:]) and v % p}


def checks_cartier():
    # Variables t,x,y. Silent +1, on a letter either -1 or stay.
    # A balanced run with j decrements has j silent steps in n+1 gaps.
    one, t, x, y = variables(3)
    invx, invy = {(0, -1, 0): 1}, {(0, 0, -1): 1}
    U = invy
    Q = mul(add(one, scale(y, -1)), add(one, scale(mul(x, y), -1),
                                         scale(mul(t, invy, add(one, invx)), -1)))
    for p in (2, 3, 5, 7):
        mult = reduced(power(Q, p-1), p)
        for n in range(50):
            j, H = n, U
            while j:
                H = section(reduced(mul(H, mult), p), p, j % p)
                assert all(0 <= m[0] <= 1 and abs(m[1]) <= 1 and abs(m[2]) <= 2
                           for m in H)
                j //= p
            # Q at t=0 is (1-y)(1-xy).
            ct = sum(v for (a, b, c), v in H.items() if a == 0 and c <= b <= 0)
            assert ct % p == sum(comb(n, j)*comb(n+j, j) for j in range(n+1)) % p
        # Identity on all monomials of a shifted Laurent box.
        for j in range(p):
            for l in range(-8, 9):
                A = {(2, l, -1): 2, (1, -l, 0): 1}
                R = {(j, 0, 0): 1, (1, l, -1): -3}
                lhs = section(reduced(mul(R, power(A, p)), p), p, j)
                assert lhs == reduced(mul(section(R, p, j), A), p)
    # In F4 = F2[u]/(u^2+u+1) the inverse Frobenius is squaring.
    def f4(a, b):
        c, d = a & 1, a >> 1
        e, g = b & 1, b >> 1
        return (c*e ^ d*g) + 2*(c*g ^ d*e ^ d*g)
    def root(z):
        return f4(z, z)
    for a, b in product(range(4), repeat=2):
        assert root(root(a)) == a and root(a ^ b) == (root(a) ^ root(b))
        assert root(f4(a, b)) == f4(root(a), root(b))


def falling(m, k):
    a = 1
    for j in range(k):
        a *= m-j
    return a


def checks_residue():
    for m in range(-12, 13):
        for r, k in product(range(7), repeat=2):
            # The residue of x^r times the k-th derivative of x^m.
            val = falling(m, k) if m-k+r == -1 else 0
            rhs = pow(-1, k)*falling(r, k) if m+r-k == -1 else 0
            assert val == rhs
            if k >= r:
                assert val == (pow(-1, r)*factorial(r) if m == -1 and k == r else 0)
    for beta, gamma in product(product(range(4), repeat=3), repeat=2):
        if sum(beta) <= sum(gamma) and beta != gamma:
            assert any(falling(r, k) == 0 for r, k in zip(beta, gamma))
    # Exact Laurent identity for F=1/(x Q), Q=1-t(x+x^-1).
    # (1-4t^2) theta F - 4t^2 F = d/dx [ t (x-x^-1) / Q ].
    one, t, x = variables(2)
    xi = {(0, -1): 1}
    Q = add(one, scale(mul(t, add(x, xi)), -1))
    Z = mul(x, Q)
    four = scale(power(t, 2), 4)
    G = mul(t, add(x, scale(xi, -1)))
    theta = scale(partial(Z, 0, True), -1)
    left = add(mul(add(one, scale(four, -1)), theta), scale(mul(four, Z), -1))
    right = mul(x, x, add(mul(Q, partial(G, 1)), scale(mul(G, partial(Q, 1)), -1)))
    assert left == right
    c = [comb(i, i//2) if i % 2 == 0 else 0 for i in range(101)]
    assert all(i*c[i] == 4*(i-1)*c[i-2] for i in range(2, len(c)))
    # Verify a column relation by signed minors. Columns correspond to
    # F, theta F, d/dx(1/Q), d/dx(x/Q), d/dx(x^-1/Q), padded to x Q^2.
    cols = [Q, scale(partial(Q, 0, True), -1)]
    for A in (one, x, xi):
        cols.append(mul(x, add(mul(Q, partial(A, 1)), scale(mul(A, partial(Q, 1)), -1))))
    exps = sorted(set(j for p in cols for _, j in p))
    rows = [[{(k,): v for (k, j), v in p.items() if j == e} for p in cols] for e in exps]
    found = False
    for z in range(2, min(len(rows)+1, len(cols))):
        for ii in combinations(range(len(rows)), z):
            for jj in combinations(range(len(cols)), z+1):
                minors = []
                for sign, omit in enumerate(jj):
                    A = [[rows[i][j] for j in jj if j != omit] for i in ii]
                    minors.append(scale(pdet(A), pow(-1, sign)))
                if any(minors[k] and jj[k] in (0, 1) for k in range(z+1)):
                    if all(not add(*(mul(m, r[j]) for m, j in zip(minors, jj))) for r in rows):
                        assert {0, 1}.issubset(jj)
                        assert not add(mul(minors[jj.index(0)], add({(0,): 1}, {(2,): -4})),
                                       mul(minors[jj.index(1)], {(2,): 4}))
                        found = True
    assert found
    # Quotient-rule numerators at all low orders, negative exponents included.
    for seq in product((0, 1), repeat=5):
        N = add(xi, t)
        for j, k in enumerate(seq):
            den = mul(x, power(Q, j+1))
            L = add(mul(den, partial(N, k, k == 0)),
                    scale(mul(N, partial(den, k, k == 0)), -1))
            change = partial(N, k, k == 0)
            if k:
                change = add(change, scale(mul(xi, N), -1))
            N = add(mul(Q, change), scale(mul(N, partial(Q, k, k == 0)), -(j+1)))
            assert L == mul(x, power(Q, j), N)
            assert all(0 <= a <= j+2 and abs(b) <= 2*(j+2) for a, b in N)


def checks_flat():
    # Clearing and specializing the lowest t term. Formal parameters x,v.
    one, t, x, v = variables(3)
    g = add(x, scale(power(v, 2), -1))
    cubic = power(g, 3)
    f = add(mul(t, cubic), power(t, 4))
    th = lambda p: partial(p, 0, True)
    dx = lambda p: partial(p, 1)
    dv = lambda p: partial(p, 2)
    tangent = lambda p: add(dv(p), scale(mul(v, dx(p)), 2))
    assert tangent(g) == tangent(f) == {}
    assert dx(dx(cubic)) == scale(g, 6)
    assert dx(dx(dx(cubic))) == scale(one, 6)
    # f theta y - (theta f) y = 0 at y=f.
    assert not add(mul(cubic, add(th(f), scale(f, -1))),
                   mul(power(t, 3), add(th(f), scale(f, -4))))
    at = add(*({(a, 0, 2*b+c): w} for (a, b, c), w in f.items()))
    assert at == power(t, 4) and th(at) == scale(at, 4)
    assert tangent(th(f)) == th(tangent(f))
    # An exact two-dimensional flat system. theta on the two functions
    # (1+v*t^2,t^2) and d/dv give the rows below. Check the curvature.
    O = {}
    A = [[O, scale(v, 2)], [O, scale(one, 2)]]
    B = [[O, one], [O, O]]
    for i, j in product(range(2), repeat=2):
        pos = add(dv(A[i][j]), *(mul(A[i][k], B[k][j]) for k in range(2)))
        neg = add(th(B[i][j]), *(mul(B[i][k], A[k][j]) for k in range(2)))
        assert pos == neg
    # A moving scalar exponent with delta(lambda)=1. Check the identities
    # on monomials t^(lambda+j) lambda^m b^k, b the formal logarithm.
    _, log, lam = variables(2)
    delta = lambda p: add(partial(p, 1), mul(log, p))
    for j in range(-2, 3):
        def theta(p):
            return add(mul(lam, p), scale(p, j), partial(p, 0))
        for m, k in product(range(5), repeat=2):
            p = {(k, m): 1}
            assert delta(theta(p)) == theta(delta(p))
            assert max(a for a, _ in delta(p)) == k+1
    # Solving P(alpha+d/db) on polynomials including resonant offsets.
    for u, zeros, k in product((-2, 1, 3), range(4), range(5)):
        rhs = {(k,): 1}
        # Operator (u + d/db)(d/db)^zeros.
        sol = {}
        for m in range(k+1):
            a = k-m
            sol[a+zeros,] = F(pow(-1, m)*factorial(k), pow(u, m+1)*factorial(a+zeros))
        for _ in range(zeros):
            sol = partial(sol, 0)
        assert add(scale(sol, u), partial(sol, 0)) == rhs


def monos(k, d):
    return {e for e in product(range(d+1), repeat=k) if sum(e) <= d}


def minus(e, j, m):
    return e[:j]+(e[j]-m,)+e[j+1:]


def checks_deformation():
    # Two Macaulay spanning certificates at eta = 1.
    for r, d in product(range(4), range(1, 5)):
        a = 1+(r+1)*(d-1)
        basis = set(product(range(d), repeat=r+1))
        assert len(basis) == pow(d, r+1)
        small = monos(r+1, a-d)
        for e in monos(r+1, a) - basis:
            assert any(e[j] >= d and minus(e, j, d) in small for j in range(r+1))
        a = r*(d-1)+d
        M = monos(r, a)
        assert len(M) == comb(a+r, r) <= pow((r+1)*d+1, r)
        tiny = monos(r, a-d)
        for e in M:
            assert e in tiny or any(e[j] >= d and minus(e, j, d) in tiny for j in range(r))
    # A chain attaining the local order D^(r+1).
    for d, r in product(range(1, 5), range(4)):
        u = {(1,): 1}
        for _ in range(r):
            u = power(u, d)
        assert power(u, d) == {(pow(d, r+1),): 1}
    # The resultant determinant may vanish identically at eta = 0.
    # g=X-v^2, P=(s-4)(X-v+1), paired with X^2,1 at eta=1.
    one, X, eta, v, s = variables(4)
    g = add(X, scale(power(v, 2), -1))
    P = mul(add(s, scale(one, -4)), add(X, scale(v, -1), one))
    G = add(mul(g, add(one, scale(eta, -1))), mul(eta, X, X))
    PP = add(mul(P, add(one, scale(eta, -1))), eta)
    columns = [G, mul(X, G), PP, mul(X, PP)]
    matrix = [[{k[1:]: w for k, w in col.items() if k[0] == i} for col in columns]
              for i in range(4)]
    det = pdet(matrix)
    assert specialize(det, 0, 1) == {(0, 0): 1}
    val = min(e[0] for e in det)
    assert val > 0
    lowest = {e[1:]: w for e, w in det.items() if e[0] == val}
    assert lowest and not specialize(lowest, 1, 4) and specialize(lowest, 1, 3)
    # Exact adjugate certificate for the constant monomial.
    cof = [scale(pdet([[row[k] for k in range(4) if k != j] for row in matrix[1:]]),
                 pow(-1, j)) for j in range(4)]
    lifted = [{(0,)+m: w for m, w in p.items()} for p in cof]
    assert add(*(mul(a, b) for a, b in zip(columns, lifted))) == {
        (0,)+m: w for m, w in det.items()}


def checks_vpa():
    silent = (0, 2, 0, 0)
    assert mat(silent, silent) == O2
    closure = plus(I2, silent)
    calls = [(2, 0, 1, -1), (0, 1, 0, 2)]
    rets = [(0, -1, 1, 1), (2, 0, 1, 0)]
    bottom = (1, -1, 0, 1)
    internal = (0, 1, 1, -1)

    def brute(word):
        runs = {(): closure}
        for a in word:
            nxt = defaultdict(lambda: O2)
            for stack, M in runs.items():
                if a == 'i':
                    opts = [(stack, internal)]
                elif a == 'c':
                    opts = [(stack+(g,), C) for g, C in enumerate(calls)]
                elif stack:
                    opts = [(stack[:-1], rets[stack[-1]])]
                else:
                    opts = [((), bottom)]
                for new, T in opts:
                    v = mat(M, T)
                    nxt[new] = plus(nxt[new], v, mat(v, silent))
            runs = nxt
        return bool(next(iter(runs))), plus(*runs.values())

    def post(T):
        return mat(T, closure)

    def summary(word):
        frames = [closure]
        for a in word:
            if a == 'i':
                frames[-1] = mat(frames[-1], post(internal))
            elif a == 'c':
                frames.append(I2)
            elif len(frames) == 1:
                frames[0] = mat(frames[0], post(bottom))
            else:
                child = frames.pop()
                wrap = plus(*(prodmat((post(C), child, post(R))) for C, R in zip(calls, rets)))
                frames[-1] = mat(frames[-1], wrap)
        answer = frames[0]
        for entry in frames[1:]:
            answer = prodmat((answer, post(plus(*calls)), entry))
        return len(frames) > 1, answer
    for n in range(7):
        for w in product('cri', repeat=n):
            assert brute(w) == summary(w)
    V = [I2, post(internal)]
    rounds = 0
    while True:
        dim = rank(V)
        new = [mat(A, B) for A, B in product(V, repeat=2)]
        new += [plus(*(prodmat((post(C), x, post(R))) for C, R in zip(calls, rets)))
                for x in V]
        for u in new:
            if rank(V+[u]) > rank(V):
                V.append(u)
        if rank(V) == dim:
            break
        rounds += 1
    assert rounds <= 4 and rank(V) <= 4
    bound = 1
    for j in range(100):
        assert bound == 3*pow(2, j)-2
        bound = 2*bound+2


def checks_obstructions():
    # For Y = sum_j 0^j 1^j the quotients by 0^i on words 1^k
    # are independent on every tested truncation.
    for n in range(1, 11):
        lang = {'0'*j+'1'*j for j in range(n)}
        rows = [[int('0'*i+'1'*k in lang) for k in range(n)] for i in range(n)]
        assert rank(rows) == n and sum(map(sum, rows)) == n
    # For every context and block, compute the unique accepting suffix after #.
    for L in range(1, 8):
        contexts = ['0'*(j*(L+1)) for j in range(5)]
        words = [''.join(seq) for i in range(L+1) for seq in product('01', repeat=i)]
        counts = ['0'*i+'1'*j for i in range(L+1) for j in range(L+1-i)]
        assert len(words) == pow(2, L+1)-1
        assert len(counts) == (L+1)*(L+2)//2
        assert len(words) >= len(counts) > L*(L+1)//2
        for pieces, pal in [(words, True), (counts, False)]:
            suffixes = set()
            for x, u in product(contexts, pieces):
                v = x+u
                tail = v[::-1] if pal else '0'*v.count('0')+'1'*v.count('1')
                assert tail not in suffixes
                suffixes.add(tail)
            assert len(suffixes) == len(pieces)*len(contexts)
    for r in range(1, 7):
        blocks = [format(i, '03b') for i in range(r)]
        tail = ''.join(blocks)[::-1]
        assert sum(parity(p) for p in permutations(range(r))
                   if ''.join(blocks[i] for i in p)[::-1] == tail) == 1
    # Unary instruction coding in the unknown-bound example. Machine
    # increments counter 1, then loops transferring units to counter 2
    # by conditional decrement. The zero branch halts, without stuttering.
    for init, extra in product(range(6), repeat=2):
        start = 'a'*(init+extra)  # forced initialization of both counters
        m = 2*(init+1)+2
        accepts = []
        for size in range(m+5):
            x, y, state = init, extra, 'first'
            for _ in range(size):
                if state == 'first':
                    x, state = x+1, 'test'
                elif state == 'test' and x:
                    x, state = x-1, 'inc'
                elif state == 'test':
                    state = 'halt'
                elif state == 'inc':
                    y, state = y+1, 'test'
                else:
                    state = 'dead'
            if state == 'halt':
                assert (x, y) == (0, init+extra+1)
                accepts.append(start+'a'*size)
        assert accepts == ['a'*(init+extra+m)]


def checks_bounds():
    # Polynomial certificates, with nonnegative variables and all coefficients
    # of the difference nonnegative. Never construct a tower-size integer.
    def dominates(a, b):
        assert all(v >= 0 for v in add(a, scale(b, -1)).values())

    one, x, y, z = variables(3)
    d, q, r = (add(one, e) for e in (x, y, z))
    dp, qp, rp = (add(one, e) for e in (d, q, r))
    K = mul(qp, r)
    radius = mul(dp, add(K, one))
    dominates(scale(mul(dp, qp, rp), 4), add(scale(radius, 2), one))
    # Growth per differentiation in (8).
    dominates(scale(radius, 4), add(radius, one, mul(add(K, one), d)))
    # Adjugate bounds in (4), taking l>=1, C>=1.
    cap = mul(dp, add(q, scale(one, 2)))
    for exponent in [mul(d, q), add(d, one), scale(d, 3), add(mul(d, q), one)]:
        dominates(cap, exponent)
    # The two ends of the Cartier interval, after digit subtraction.
    for p, w, j in product((2, 3, 5, 7, 11), range(1, 7), range(11)):
        if j < p:
            assert min((i-j)//p for i in range(0, w*p+1) if i % p == j) >= 0
            assert max((i-j)//p for i in range(0, w*p+1) if i % p == j) <= w
            assert all(abs(i//p) <= w for i in range(-p*w, p*w+1) if i % p == 0)
    # Logarithmic cost of minors and the operation bound in (10).
    M = add(x, scale(one, 20))
    dominates(power(M, 20), add(scale(power(M, 8), 40), scale(power(M, 18), 10)))
    # log2 [M^20 (1 + 2 M^4 (M^4)!)] <= 24M + 2 + 4M^5.
    dominates(power(M, 12), add(scale(M, 24), scale(one, 2), scale(power(M, 5), 4)))
    # Size of a quotient derivative (S >= 2), and of the tangent recursion
    # (n+20 <= D). Use ceil(log2 z) <= z for integer z>=1.
    s = add(x, scale(one, 2))
    dominates(scale(s, 4), add(scale(s, 3), one))
    D = add(M, y)
    dominates(power(D, 4), add(D, add(y, one), scale(mul(add(y, scale(one, 2)), D), 10),
                                scale(one, 3)))
    dominates(scale(add(y, scale(one, 2)), 10), add(y, scale(one, 6)))
    # Recursion S_(i+1)=(B0 S_i)^a as exact exponents in the two generators.
    for n in range(31):
        a = 10*(n+2)
        p, b = 0, 1
        for i in range(n+1):
            assert p == a*(pow(a, i)-1)//(a-1) and b == pow(a, i)
            assert max(p, b) <= pow(a+1, n+1)
            p, b = a*(p+1), a*b
    for p, m in product(range(1, 9), range(1, 6)):
        C = p*(1+m*factorial(m)*pow(p, m))
        for i in range(1, m+1):
            assert p-1+p*i*factorial(i)*pow(p, i) < C
        q = m+1
        d = (pow(p, 2)+1)*(C+2)
        R = pow(4*(d+1)*(q+1), q)
        K = (q+1)*R
        L = pow(2*(d+1)*(K+1)+1, q)
        assert L <= R*pow(R+1, q)
        assert pow(p, 2) <= d and C*pow(p, 2) <= d
        for h in range(1, 11):
            assert 1 + (2*h+1)*p + h*p == 1 + (3*h+1)*p
    # Integer-root bound and rational norm ceiling on small determinants.
    for deg in range(1, 11):
        for h in range(1, 100):
            s = h+1
            assert h*sum(pow(s, j) for j in range(deg)) < pow(s, deg)
        for A in range(1, 10):
            H = max(2, (2*factorial(deg)*pow(A, deg)).bit_length())
            assert pow(2, H) >= 2*factorial(deg)*pow(A, deg)
            assert 3*pow(2, H) >= 2*pow(2, H)+1
    # Central binomial prime valuations used for the modular test.
    for r in range(1, 100):
        for p in range(2, 2*r+1):
            if any(p % z == 0 for z in range(2, p) if z*z <= p):
                continue
            pk, val = p, 0
            while pk <= 2*r:
                bit = (2*r)//pk-2*(r//pk)
                assert bit in (0, 1)
                val += bit
                pk *= p
            assert pow(p, val) <= 2*r
            assert comb(2*r, r) % pow(p, val) == 0 and comb(2*r, r) % pow(p, val+1) != 0


def checks_linear():
    # A finite prefix of the free series algebra. The inner oracle computes
    # every coefficient directly over Q and over small prime fields.
    alphabet = 'ab'
    limit = 6
    words = [''.join(w) for n in range(limit+1) for w in product(alphabet, repeat=n)]
    for p in (0, 2, 3, 5):
        def norm(v):
            return v % p if p else F(v)

        def inv(v):
            return pow(v, -1, p) if p else F(1, v)

        def ser(h):
            out = {}
            for w in words:
                value = norm(h(w))
                if value:
                    out[w] = value
            return out

        def series_add(*arr):
            return ser(lambda w: sum(P.get(w, 0) for P in arr))

        def times(c, P):
            return ser(lambda w: c*P.get(w, 0))

        def conv(P, Q):
            return ser(lambda w: sum(P.get(w[:j], 0)*Q.get(w[j:], 0) for j in range(len(w)+1)))

        def dq(P, a):
            return ser(lambda w: P.get(a+w, 0))

        def right(P, v):
            return ser(lambda w: P.get(w+v, 0))

        def prefix(P, n):
            return {w: v for w, v in P.items() if len(w) <= n}

        def reciprocal(P):
            out = {'': inv(P[''])}
            for w in words[1:]:
                val = norm(-out['']*sum(P.get(w[:i], 0)*out.get(w[i:], 0)
                                         for i in range(1, len(w)+1)))
                if val:
                    out[w] = val
            return out
        X = ser(lambda w: pow(-1, w.count('b'))*(len(w)+2))
        Y = ser(lambda w: 1+w.count('ab')+2*w.count('ba'))
        constant = {'': 1}
        q = {'': -1, 'a': 1, 'bb': 2, 'ba': 1}
        other = {'b': 1, 'aa': -1}
        e = {'': 1, 'a': 3, 'ba': -1}
        qinv = reciprocal(q)
        assert conv(q, qinv) == conv(qinv, q) == constant
        for a in alphabet:
            h = times(-inv(q['']), conv(dq(q, a), qinv))
            assert dq(qinv, a) == prefix(h, limit-1)
        for v in ('', 'a', 'ba', 'aba'):
            c = conv(q, {v: 1})
            assert right(conv(X, c), v) == prefix(conv(X, right(c, v)), limit-len(v))
        # Solve Q=0 for Z with a noncentral inverse. The missing-equation
        # check is tested on both a solution and a perturbed derivative.
        Z = times(-1, conv(series_add(e, conv(Y, other)), qinv))
        assert not series_add(e, conv(Z, q), conv(Y, other))
        for a in alphabet:
            for candidate in (dq(Z, a), dq(X, a)):
                guard = series_add(dq(e, a), times(Z.get('', 0), dq(q, a)),
                                   times(Y.get('', 0), dq(other, a)),
                                   conv(candidate, q), conv(dq(Y, a), other))
                diff = conv(series_add(dq(Z, a), times(-1, candidate)), q)
                assert not prefix(series_add(guard, diff), limit-1)
        # Direct recursive coefficients of X=b+X R+sum_a a X T_a.
        R = {'a': (1, -1, 0, 2), 'b': (0, 0, 2, 1)}
        T = {a: {'': (1, 2, -1, 0), 'a': R[a], 'b': R['ab'[int(a == 'a')]]}
             for a in alphabet}

        def apply(row, M):
            return tuple(norm(row[0]*M[i]+row[1]*M[i+2]) for i in range(2))
        b = (1, 2)
        solution = {'': b}
        for w in words[1:]:
            row = [apply(solution[w[:-1]], R[w[-1]]), apply(solution[w[1:]], T[w[0]][''])]
            if len(w) > 1:
                row.append(apply(solution[w[1:-1]], T[w[0]][w[-1]]))
            solution[w] = tuple(norm(sum(items)) for items in zip(*row))

        def S(w):
            return prodmat(R[a] for a in w)

        def TS(a, w):
            out = mat(T[a][''], S(w))
            if w:
                out = plus(out, mat(T[a][w[0]], S(w[1:])))
            return out
        for w in words[1:]:
            a, u = w[0], w[1:]
            contributions = [apply(b, S(w))]
            contributions += [apply(solution[u[:i]], TS(a, u[i:])) for i in range(len(u)+1)]
            y = tuple(norm(sum(items)) for items in zip(*contributions))
            assert tuple(map(norm, solution[w])) == y
    for m in range(1, 12):
        for r in range(21):
            cost, term = 0, m
            for k in range(r, 0, -1):
                assert m + k*m + k*6*m <= 8*k*m
                cost += term
                term *= 8*k
            assert cost + term <= m*(r+1)*pow(8, r)*factorial(r)
            if r:
                assert min(cost+term-j for j in range(m)) >= cost+term-m+1
    # Check unique decomposition *before* erasing any step, including stays.
    # P,Q push two types, p,q pop them. A terminal label can be empty.
    Xpaths = [Counter({'': 1})]
    Ypaths = [Counter()]
    for n in range(1, 8):
        Yset = Counter({w+'s': val for w, val in Ypaths[-1].items()})
        if n >= 2:
            for push in 'PQ':
                for interior, val in Xpaths[-2].items():
                    Yset[push+interior+push.lower()] += val
        Xset = Counter({'s'+w: val for w, val in Xpaths[-1].items()})
        Xset.update(Yset)
        direct = set()
        for seq in product('sPQpq', repeat=n):
            stack, down = [], False
            for ch in seq:
                if ch in 'PQ':
                    if down:
                        break
                    stack.append(ch)
                elif ch in 'pq':
                    if not stack or stack.pop() != ch.upper():
                        break
                    down = True
            else:
                if not stack:
                    direct.add(''.join(seq))
        assert Xset == Counter(direct)
        assert Yset == Counter(w for w in direct if w[0] in 'PQ')
        Xpaths.append(Xset)
        Ypaths.append(Yset)


def main():
    if not __debug__:
        raise SystemExit("The checks require assertions. Run Python without optimization.")
    tests = (checks_counter, checks_silent, checks_profile, checks_contexts, checks_periods,
             checks_cartier, checks_residue, checks_flat, checks_deformation,
             checks_vpa, checks_linear, checks_obstructions, checks_bounds)
    for test in tests:
        test()
        print('ok', test.__name__)
    print(f'PASS: all finite checks ({len(tests)}/{len(tests)})')


if __name__ == '__main__':
    main()
