"""Sections 15 and 16. Check the cyclic transport and build the flag inputs."""
from itertools import product
from pathlib import Path

# Entries of a matrix over k[e]/e^2 are stored by (row,column,e-degree).
def plus(a,b,t=1):
    c = a.copy()
    for j,v in b.items():
        c[j] = (c.get(j,0)+t*v) % p
        if c[j] == 0:
            del c[j]
    return c


def mul(a,b):
    c = {}
    for (i,j,r),v in a.items():
        for (h,l,s),w in b.items():
            if h == j and r+s < 2:
                c = plus(c,{(i,l,r+s):v*w})
    return c


def eye(n):
    return {(i,i,0):1 for i in range(n)}


def read(word,n,m):
    if n*m == 0:
        assert word == '.'
        return {}
    assert len(word) == n*m and set(word) <= set('01e-E')
    return {(j//m,j%m,int(c in 'eE')):(1 if c in '1e' else p-1)
            for j,c in enumerate(word) if c != '0'}


def flatten(seq):
    return {(i,*j):v for i,a in enumerate(seq) for j,v in a.items()}


def eliminate(columns):
    """Yield a pivot key and reduced column, or None and a relation."""
    basis = {}
    for i,col in enumerate(columns):
        rel = {i:1}
        while col and min(col) in basis:
            j = min(col)
            c,r = basis[j]
            v = -col[j] * pow(c[j],-1,p)
            col,rel = plus(col,c,v),plus(rel,r,v)
        if col:
            basis[min(col)] = col,rel
            yield min(col),col
        else:
            yield None,rel


def rank(cols):
    return sum(i is not None for i,c in eliminate(cols))


def smith(f,n,m):
    """Smith bases on the source k^m and target k^n, checked by multiplication."""
    unit = sorted((i,j) for i,j,s in f if not s)
    c,r = dict(unit),{j:i for i,j in unit}
    s,t,pure = {},{},[]
    for i,j,l in f:
        if l:
            if i in c:
                s[c[i],j,1] = p-1
            elif j in r:
                t[i,r[j],1] = 1
            else:
                pure.append((i,j))
    I,B = len(unit),len(pure)
    def bases(used,d,h):
        order = used+[i for i in range(d) if i not in used]
        a = {(i,j,0):1 for j,i in enumerate(order)}
        b = {(j,i,0):1 for j,i in enumerate(order)}
        mat,inv = mul(plus(eye(d),h),a),mul(b,plus(eye(d),h,-1))
        assert mul(mat,inv) == mul(inv,mat) == eye(d)
        return mat,inv
    S,Si = bases([j for i,j in unit+pure],m,s)
    T,Ti = bases([i for i,j in unit+pure],n,t)
    assert mul(Ti,mul(f,S)) == {(i,i,int(i >= I)):1 for i in range(I+B)}
    C,K = n-I-B,m-I-B
    blocks = [('C',I+B+j) for j in range(C)] + [('B',I+j) for j in range(B)]
    return S,Si,T,Ti,blocks+[('K',I+B+j) for j in range(K)]

class Atom:
    def __init__(self,row):
        name,h,*words = row.split()
        assert len(h) == 4 and len(words) == 8
        self.name = name
        self.next = name[0]+str((int(name[1])+1)%5)
        self.h = m = list(map(int,'0'+h+'0'))
        self.f = [{}]+[read(words[i-1],m[i+1],m[i]) for i in (1,2,3)]+[{}]
        self.sm = [smith(f,m[i+1],m[i]) for i,f in enumerate(self.f)]
        self.w = [len(s[-1]) for s in self.sm]
        self.beta = [read(words[3+i],d,d) for i,d in enumerate(self.w)]

    def signature(self):
        h = self.h
        def distance(i,j):
            f = eye(h[i])
            for r in range(i,j):
                f = mul(self.f[r],f)
            return h[i]+h[j]-rank(mul(f,{(x,0,t):1})
                                   for x in range(h[i]) for t in (0,1))
        return self.w+[h[2],distance(1,3),distance(2,4),h[3],distance(1,4)]


def hom(A,B):
    # Solve g[i+1] f_A[i] = f_B[i] g[i] by column dependencies.
    keys = [(i,a,b,t) for i in range(1,5)
            for a,b,t in product(range(B.h[i]),range(A.h[i]),range(2))]
    def equation(i,a,b,t):
        z = [{} for _ in range(5)]
        z[i-1] = mul({(a,b,t):1},A.f[i-1])
        z[i] = plus({},mul(B.f[i],{(a,b,t):1}),-1)
        return flatten(z)
    for j,rel in eliminate(equation(*key) for key in keys):
        if j is None:
            g = [{} for _ in range(6)]
            for index,v in rel.items():
                i,*pos = keys[index]
                g[i][tuple(pos)] = v
            yield g


def local(A):
    # On the kernel of one rank-one residue map the square vanishes modulo e.
    assert 1 in A.h
    i = A.h.index(1)
    generators = []
    for g in hom(A,A):
        c = g[i].get((0,0,0),0)
        generators.append([plus({k:v for k,v in x.items() if k[-1]==0},eye(d),-c)
                           for d,x in zip(A.h,g)])
    for x,y in product(generators,repeat=2):
        assert all(not mul(a,b) for a,b in zip(x,y))


def space(A,B):
    # Boundary maps in the order C,B,K.
    for g in hom(A,B):
        row = [{} for _ in range(5)]
        for i,(a,b) in enumerate(zip(A.sm,B.sm)):
            U = mul(b[1],mul(g[i],a[0]))
            V = mul(b[3],mul(g[i+1],a[2]))
            for r,(R,j) in enumerate(b[-1]):
                for c,(S,k) in enumerate(a[-1]):
                    u,t = [U.get((j,k,l),0) for l in (0,1)]
                    v,s = [V.get((j,k,l),0) for l in (0,1)]
                    X,P = {'CC':(v,s), 'BB':(v,s-t), 'KK':(u,-t),
                           'CB':(s,0), 'BK':(-t,0), 'BC':(0,v),
                           'KB':(0,u)}.get(R+S,(0,0))
                    for l,z in enumerate((X,P)):
                        if z%p:
                            row[i][r,c,l] = z%p
        yield row
    for i,(a,b) in enumerate(zip(A.sm,B.sm)):
        for r,(R,j) in enumerate(b[-1]):
            for c,(S,k) in enumerate(a[-1]):
                for t in {'CK':(0,1),'CB':(1,),'BK':(1,)}.get(R+S,()):
                    row = [{} for _ in range(5)]
                    row[i][r,c,t] = 1
                    yield row

def verify(prime):
    global p
    p = prime
    atoms = [Atom(s) for s in Path(__file__).with_name('labels.txt').read_text().splitlines()]
    byname = {a.name:a for a in atoms}
    assert len(atoms) == 40
    assert set(byname) == {f'{i}{j}' for i in range(1,9) for j in range(5)}
    assert len({tuple(a.signature()) for a in atoms}) == 40
    for a in atoms:
        local(a)
        assert sum(a.w) == [0,2,2,3,3,4,4,5,6][int(a.name[0])]
        assert byname[a.next].w == a.w[1:]+a.w[:1]
        for i,d in enumerate(a.w):
            u,b = eye(d),a
            for j in range(5):
                u = mul(b.beta[(i-j)%5],u)
                b = byname[b.next]
            assert u == eye(d) and b is a

    spaces = {(a,b):list(space(a,b)) for a,b in product(atoms,repeat=2)}
    dims = {pair:rank(map(flatten,L)) for pair,L in spaces.items()}
    for (a,b),L in spaces.items():
        aa,bb = byname[a.next],byname[b.next]
        # Compare beta_B L(A,B) with L(A',B') beta_A, old grade order.
        left = [flatten([mul(b.beta[i],z[i]) for i in range(5)]) for z in L]
        right = [flatten([mul(z[i-1],a.beta[i]) for i in range(5)])
                 for z in spaces[aa,bb]]
        assert dims[a,b] == dims[aa,bb] == rank(left+right), (a.name,b.name)
        ambient = 2*sum(x*y for x,y in zip(a.w,b.w))
        assert dims[a,b]+dims[b,a] == ambient
        for z in L:
            for y in spaces[b,a]:
                assert sum(v*y[i].get((c,r,1-t),0) for i,x in enumerate(z)
                           for (r,c,t),v in x.items()) % p == 0
            if a is b:
                assert sum(v*x.get((c,r,0),0) for x in z
                           for (r,c,t),v in x.items() if t) % p == 0
    # Composition for all 40^3 ordered triples at once for each source and target.
    bases = {k:[v for i,v in eliminate(map(flatten,L)) if i is not None]
             for k,L in spaces.items()}
    for a,b in spaces:
        rows = bases[a,b].copy()
        if a is b:
            rows.append(flatten(map(eye,a.w)))
        for c in atoms:
            for x,y in product(bases[c,b],bases[a,c]):
                z = {}
                for (i,r,k,t),u in x.items():
                    for (j,l,s,h),v in y.items():
                        if i == j and k == l and t+h < 2:
                            z = plus(z,{(i,r,s,t+h):u*v})
                if z:
                    rows.append(z)
        assert rank(rows) == dims[a,b]
    print('OK',p,'atoms',len(atoms),'ordered pairs',len(spaces),'total dimension',sum(dims.values()),
          'triples',len(atoms)**3)


    return byname, bases


def vectors(total, weights=(1,2,2,3,3,4,4,5,6)):
    """Fixed multiplicities in lexicographic order, including isolated summands."""
    if not weights:
        if total == 0:
            yield ()
        return
    for n in range(total // weights[0] + 1):
        for tail in vectors(total - n * weights[0], weights[1:]):
            yield (n,) + tail


def folded(d, index, m, atoms, bases):
    """Assemble all five grades, transport to grade zero, reduce modulo e."""
    w = d - m[0]
    names = [(f'{i}{j}', k) for i in range(1,9) for k in range(m[i]) for j in range(5)]
    A = [atoms[s] for s,k in names]
    successor = [names.index((atoms[s].next,k)) for s,k in names]
    slots = []
    for i in range(5):
        order = [(a,r) for block in 'CBK' for a,x in enumerate(A)
                 for r,(kind,_) in enumerate(x.sm[i][-1]) if block == kind]
        assert len(order) == w
        slots.append({key:r for r,key in enumerate(order)})

    # beta[i] maps grade i to i-1, permuting the summands as it goes.
    beta = [{(slots[i-1][successor[a],r], slots[i][a,c], t):z
             for a,x in enumerate(A) for (r,c,t),z in x.beta[i].items()}
            for i in range(5)]
    T,U = [eye(w) for _ in range(5)], [eye(w) for _ in range(5)]
    for i in range(1,5):
        T[i] = mul(T[i-1],beta[i])
        U[-i] = mul(beta[1-i],U[1-i])
    assert mul(T[4],beta[0]) == eye(w)
    assert all(mul(t,u) == eye(w) for t,u in zip(T,U))

    # One ordered pair of summands per orbit. Take its orbit sum at grade zero.
    rows = []
    for a,b in product(range(len(A)),repeat=2):
        if A[a].name[1] != '0':
            continue
        for z in bases[A[a],A[b]]:
            row = {}
            for i in range(5):
                cell = {(slots[i][b,r],slots[i][a,c],t):x
                        for (j,r,c,t),x in z.items() if i == j}
                row = plus(row,mul(T[i],mul(cell,U[i])))
            rows.append(row)
    assert len(rows) == rank(rows) == w*w

    # Retain original lifts of an independent set in the projection.
    def constant(x):
        return {k:v for k,v in x.items() if k[2] == 0}
    lifts = [x for x,(pivot,_) in zip(rows,eliminate(map(constant,rows)))
             if pivot is not None]
    lifts.extend({(r,c,0):1} for r in range(w,d) for c in range(w,d))
    n = len(lifts)
    assert rank(map(constant,lifts)) == n and 0 < n <= d*d
    # The alternating form is trace(X'Y). The isolated matrix block has zero form.
    out = [[p*p,d,index,n]]
    for x in lifts:
        matrix = [x.get((r,c,0),0) for r in range(d) for c in range(d)]
        phase = [sum(v*y.get((c,r,0),0) for (r,c,t),v in x.items() if t) % p
                 for y in lifts]
        out.append(matrix + phase)
    return ''.join(' '.join(map(str,row)) + '\n' for row in out)


def matrices():
    blocks = {}
    for prime in (2,3):
        atoms,bases = verify(prime)
        for d,size in [(4,10),(6,27),(8,63)]:
            V = list(vectors(d))
            assert len(V) == size
            for i,m in enumerate(V):
                blocks[prime**2,d,i] = folded(d,i,m,atoms,bases)
    return blocks
