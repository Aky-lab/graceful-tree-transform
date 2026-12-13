"""Exact checks for the determinant transform and its inverse, no dependencies."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb
from random import Random




def signature(n, edges):
    adj = [[] for _ in range(n)]
    for a,b in edges:
        adj[a].append(b)
        adj[b].append(a)
    def rooted(v, parent):
        return '(' + ''.join(sorted(rooted(w,v) for w in adj[v] if w != parent)) + ')'
    return min(rooted(v,-1) for v in range(n))


def trees_up_to(bound):
    current = [()]
    yield 1,current
    for n in range(2,bound+1):
        unique = {}
        for edges in current:
            for parent in range(n-1):
                new = edges + ((parent,n-1),)
                unique.setdefault(signature(n,new),new)
        current = list(unique.values())
        yield n,current





def rank_trees(n):
    groups=list(range(n))
    adj=[[] for _ in groups]
    def find(x):
        while groups[x]!=x:
            x=groups[x]
        return x
    def generate(d):
        if d==0:
            yield adj
            return
        for x in range(n-d):
            y=x+d
            a,b=find(x),find(y)
            if a==b:
                continue
            groups[a]=b
            adj[x].append(y)
            adj[y].append(x)
            yield from generate(d-1)
            adj[y].pop()
            adj[x].pop()
            groups[a]=a
    yield from generate(n-1)





def det(array, p):
    b = [[x % p for x in row] for row in array]
    n = len(b)
    value = 1
    for i in range(n):
        if not b[i][i]:
            for j in range(i + 1, n):
                if b[j][i]:
                    b[j], b[i] = b[i], b[j]
                    value = -value
                    break
            else:
                return 0
        value = value * b[i][i] % p
        inv = pow(b[i][i], -1, p)
        for j in range(i + 1, n):
            if b[j][i]:
                q = b[j][i] * inv % p
                for a in range(i + 1, n):
                    b[j][a] = (b[j][a] - q * b[i][a]) % p
    return value


def prod(a, p):
    z = 1
    for x in a:
        z = z * x % p
    return z


def delta(x, p):
    return prod((y - z for z, y in combinations(x, 2)), p)


def poly(roots, p):
    c = [1]
    for x in roots:
        c = [(a + x * b) % p for a, b in zip(c + [0], [0] + c)]
    return c


def matrix(x, p):
    return [poly((-z for j, z in enumerate(x) if i != j), p) for i in range(len(x))]


def inverse(x, p):
    n = len(x)
    return [
        [
            pow(b, n - 1 - a, p) * pow(prod((b - c for c in x if c != b), p), -1, p) % p
            for b in x
        ]
        for a in range(n)
    ]


def check_inverse(x, p):
    m = matrix(x, p)
    assert det(m, p) == delta(x, p)
    u = inverse(x, p)
    for i, r in enumerate(m):
        for j, c in enumerate(zip(*u)):
            assert sum(a * b for a, b in zip(r, c)) % p == (i == j)


def transformed(m):
    n = len(m)
    return {
        (i, j): [
            sum(a[k] * b[k + d] - a[k + d] * b[k] for k in range(n - d))
            for d in range(1, n)
        ]
        for i, a in enumerate(m)
        for j, b in enumerate(m)
    }


def incidence(n, edges):
    return [[int(j == t) - int(i == t) for t in range(1, n)] for i, j in edges]


def base(x, edges, p):
    n = len(x)
    sign = det(incidence(n, edges), p)
    if not sign:
        return 0
    used = {tuple(sorted(e)) for e in edges}
    return (
        sign
        * delta(x, p)
        * prod(
            (
                1 - x[i] * x[j]
                for i, j in combinations(range(n), 2)
                if (i, j) not in used
            ),
            p,
        )
        % p
    )


def treecheck(a, x, p, lists):
    count = good = 0
    for edges in lists:
        v = det([a[e] for e in edges], p)
        assert v == base(x, edges, p), (edges, x, v)
        count += 1
        good += int(v != 0)
    return count, good


def trees_only(n):
    if n == 2:
        yield [(0, 1)]
        return
    for code in product(range(n), repeat=n - 2):
        left = set(range(n))
        edges = []
        for i, v in enumerate(code):
            x = min(left.difference(code[i:]))
            left.remove(x)
            edges.append((x, v))
        edges.append(tuple(sorted(left)))
        yield edges


def check_graphs(rng):
    p = 1000000007
    unordered = paired = extra = 0
    for n in range(2, 8):
        x = list(range(n))
        all_edges = list(combinations(range(n), 2))
        ct, good = treecheck(
            transformed(matrix(x, p)), x, p, combinations(all_edges, n - 1)
        )
        assert ct == comb(len(all_edges), n - 1) and good == n ** (n - 2)
        unordered += ct
        for h in range(1, n // 2 + 1):
            x = list(range(2, 2 + n - h)) + [pow(i, -1, p) for i in range(2, h + 2)]
            ct, good = treecheck(transformed(matrix(x, p)), x, p, trees_only(n))
            assert ct == n ** (n - 2) and good == (
                2**h * n ** (n - h - 2) if n > 2 else 1
            )
            paired += ct
    for n in range(2, 26):
        for _ in range(4):
            x = rng.sample(range(p), n)
            x[0] = 0
            check_inverse(x, p)
            k = transformed(matrix(x, p))
            for _ in range(12):
                seq = rng.sample(range(n), n)
                e = [(seq[i], seq[rng.randrange(i)]) for i in range(1, n)]
                if rng.randrange(2):
                    e = [(rng.randrange(n), rng.randrange(n)) for _ in e]
                rng.shuffle(e)
                treecheck(k, x, p, [e])
                extra += 1
    print(
        "Graph lists",
        unordered,
        "matching restrictions",
        paired,
        "larger/random lists",
        extra,
    )


def chi(x, n):
    if len(set(x)) < n:
        return 0
    return (-1) ** sum(a > b for a, b in combinations(x, 2))


def signed(n, e, f):
    ds = [f[v] - f[u] for u, v in e]
    if 0 in ds:
        return 0
    return chi([abs(d) for d in ds], n - 1) * (-1) ** sum(d < 0 for d in ds)


def assignments(n, x, p):
    for edges in trees_only(n):
        b = base(x, edges, p)
        if not b:
            continue
        for order in permutations(range(n - 1)):
            for swaps in product((False, True), repeat=n - 1):
                pairs = [
                    edges[i][::-1] if flip else edges[i]
                    for i, flip in zip(order, swaps)
                ]
                yield pairs, (-1) ** sum(swaps) * chi(order, n - 1) * b % p


def check_sum(n, e, x, p, y):
    # Formula (3), with a generic parameter and one forced pair.
    u = inverse(x, p)
    z = 0
    tests = list(product(range(n), repeat=n)) if n <= 4 else []
    sums = [0] * len(tests)
    for pairs, b in assignments(n, x, p):
        c = list(y)
        const = b
        for (i, j), (a, g) in zip(e, pairs):
            c[i] = c[i] * x[a] % p
            c[j] = c[j] * x[g] % p
            const = const * u[-1][a] * u[-1][g] % p
        z += const * delta(c, p)
        for i, f in enumerate(tests):
            w = b
            for (s, t), (a, g) in zip(e, pairs):
                w = w * u[f[s]][a] * u[f[t]][g] % p
            sums[i] += w
    assert all(v % p == signed(n, e, f) % p for f, v in zip(tests, sums))
    want = sum(
        signed(n, e, f)
        * chi([n - 1 - i for i in f], n)
        * prod((pow(y[i], n - 1 - f[i], p) for i in range(n)), p)
        for f in permutations(range(n))
    )
    assert z % p == want % p
    return len(tests)


def primitive_n(n, p):
    return next(
        v
        for a in range(2, p)
        for v in [pow(a, (p - 1) // n, p)]
        if pow(v, n, p) == 1 and all(pow(v, j, p) != 1 for j in range(1, n))
    )


def Fourier(n, e, p, sign):
    # The two embeddings zeta and zeta^{-1} play conjugate roles.
    zeta = pow(primitive_n(n, p), sign, p)
    x = [pow(zeta, i, p) for i in range(n)]
    m = matrix(x, p)
    assert all(m[i][j] == pow(zeta, i * j, p) for i in range(n) for j in range(n))
    k = transformed(m)
    inv = defaultdict(int)
    for pairs, b in assignments(n, x, p):
        assert det([k[t] for t in pairs], p) == b
        s = [0] * n
        for (i, j), (a, g) in zip(e, pairs):
            s[i] += a
            s[j] += g
        inv[tuple(j % n for j in s)] += b
    coef = defaultdict(int)
    perm = [(q, chi(q, n)) for q in permutations(range(n))]
    for s, b in inv.items():
        for q, sg in perm:
            coef[tuple((a + c) % n for a, c in zip(s, q))] += b * sg
    return coef


def check_dual(rng):
    p = 1000000007
    checks = orders = grace = 0
    for n, T in trees_up_to(5):
        if n < 2:
            continue
        for e in T:
            y = rng.sample(range(1, p), n)
            for x in (list(range(n)), [2, pow(2, -1, p)] + list(range(3, n + 1))):
                checks += check_sum(n, e, x, p, y)
            p0 = 1000000021  # 1 modulo 60
            a = Fourier(n, e, p0, 1)
            b = Fourier(n, e, p0, -1)
            total = (
                sum(v * b.get(s, 0) for s, v in a.items())
                * pow(n, -4 * (n - 1), p0)
                % p0
            )
            direct = sum(signed(n, e, f) ** 2 for f in permutations(range(n)))
            assert total == direct, (n, e, total, direct)
            if n == 4 and max(Counter(v for pair in e for v in pair).values()) == 2:
                assert a[(0,) * n] % p0 == 0
            orders += 1
            grace += direct
    print(
        "Inverse function checks",
        checks,
        "Fourier shapes",
        orders,
        "named labelings",
        grace,
    )


def matrix_minor(x, p):
    return det(
        [
            [
                (x[i - d] if i >= d else 0) - (x[i + d] if i + d < len(x) else 0)
                for d in range(1, len(x))
            ]
            for i in range(1, len(x))
        ],
        p,
    )


def check_degrees(rng):
    p = 1000000007
    check = trees = 0
    for m in range(1, 28):
        sums = Counter()
        shapes = defaultdict(set)
        if m <= 8:
            for a in rank_trees(m + 1):
                edges = sorted(
                    ((i, j) for i in range(m + 1) for j in a[i] if j > i),
                    key=lambda e: e[1] - e[0],
                )
                deg = tuple(map(len, a))
                sig = det(incidence(m + 1, edges), p)
                sums[deg] += 1 if sig == 1 else -1
                trees += 1
                if m <= 6:
                    shapes[deg].add(signature(m + 1, edges))
        r, s = m//2, (m-1)//2
        if sums:
            got = Counter()
            for degree, value in sums.items():
                got[degree[0]-1,degree[-1]-1] += value
            expected = Counter()
            for i in range(r+1):
                for j in range(s+1):
                    for k in range(s-j+1):
                        expected[i+j,r-i+k] += (-1)**(r-i+s-j-k)*comb(r,i)*comb(s,j)*comb(s-j,k)
            assert all(got[u]==expected[u] for u in set(got)|set(expected))
        for a,b in [(1,1),(3,3),(7,-6),(4,7),(9,2),(13,0)]:
            assert matrix_minor([a]+[1]*(m-1)+[b],p)==a*pow(a-b,r,p)*pow(a+b-1,s,p)%p
        if m < 6:
            assert all(sums.values())
        if m == 6:
            assert sums[3, 1, 2, 1, 2, 1, 2] == 0 and (3, 1, 2, 1, 2, 1, 2) in sums
            sub = signature(
                7, [(0, i) for i in range(1, 4)] + [(i, i + 3) for i in range(1, 4)]
            )
            assert any(sub in s for s in shapes.values()) and all(
                len(s) > 1 for s in shapes.values() if sub in s
            )
        for t in range(6):
            roots = rng.sample(range(1, p), m)
            if t == 0 and m > 1:
                roots[0] = pow(roots[1], -1, p)
            x = [u * 13 % p for u in poly(roots, p)]
            val = matrix_minor(x, p) * pow(13, -1, p) % p
            assert (
                val
                == pow(13, m - 1, p)
                * prod((1 - a * b for a, b in combinations(roots, 2)), p)
                % p
            )
            if sums:
                assert (
                    val
                    == sum(
                        w * prod((pow(y, d - 1, p) for y, d in zip(x, k)), p)
                        for k, w in sums.items()
                    )
                    % p
                )
            r = rng.randrange(p)
            new = [(a + r * b) % p for a, b in zip(x + [0], [0] + x)]
            assert (
                matrix_minor(new, p)
                == val * 13 * sum(y * pow(-r, i, p) for i, y in enumerate(x)) % p
            )
            check += 1
    print("Signed trees", trees, "cofactor, factorization and recursion tests", check)


if __name__ == "__main__":
    rng = Random(168)
    check_dual(rng)
    check_degrees(rng)
    check_graphs(rng)
