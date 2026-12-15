#!/usr/bin/env python3
"""Recompute the finite calculation in Sections 10 and 15–18 without Lean."""
import argparse
import concurrent.futures
from pathlib import Path
import subprocess
import sys
import tempfile

from rotation import matrices
from ten import normalized

HERE = Path(__file__).resolve().parent


def count(exe, key, block):
    run = subprocess.run([exe, '900000000000'], input=block, text=True,
                         stdout=subprocess.PIPE, check=True)
    tokens = run.stdout.split()
    if len(tokens) != 11:
        raise RuntimeError(f'{key}: unexpected output {run.stdout!r}')
    q,d,i,n,r,*stats = map(int,tokens[:10])
    if (q,d,i) != key or n != int(block.splitlines()[0].split()[3]):
        raise RuntimeError(f'{key}: wrong identifier or dimension')
    if not 0 <= r < 5:
        raise RuntimeError(f'{key}: work limit exceeded or invalid residue {r}')
    return r


def calculate(blocks, jobs, full):
    # Start several of the expensive rows first. The order has no mathematical role.
    long = [(9,8,i) for i in (41,36,19,20,17,12,16,38,24,21,26,14,13,22,18,15)]
    wanted = {k for k in blocks if full or k[1] < 8 or k[2] == 0}
    order = long + sorted(wanted-set(long),reverse=True) if full else sorted(wanted)
    assert len(wanted) == len(order) == (200 if full else 76)
    values = {}
    with tempfile.TemporaryDirectory(dir='.') as folder:
        exe = Path(folder).resolve()/'count'
        subprocess.run(['g++','-std=c++20','-O3','-march=native','-fno-ipa-icf',
                        '-D_GLIBCXX_ASSERTIONS','-Wall', HERE/'count.cpp','-o',exe],check=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
            tasks = {pool.submit(count,exe,k,blocks[k]): k for k in order}
            for task in concurrent.futures.as_completed(tasks):
                values[tasks[task]] = task.result()
                if len(values)%20 == 0:
                    print(f'{len(values)} of {len(order)} terms',file=sys.stderr,flush=True)
    assert set(values) == wanted
    return values


def report(values, ten, full):
    sums = {}
    for d,n in [(4,10),(6,27),(8,63)]:
        if not full and d == 8:
            print('Width 8, index 0, q=4 and 9:', values[4,8,0],values[9,8,0])
            print('Partial check. Run with --full to include all terms and test cancellation.')
            return
        for q in (4,9):
            row = [values[q,d,i] for i in range(n)]
            sums[q,d] = sum(row)%5
            print(f'width {d}   q={q}   sum mod 5 = {sums[q,d]}   '+''.join(map(str,row)))
        changes = [(i, values[4,d,i]-values[9,d,i]) for i in range(n)
                   if values[4,d,i] != values[9,d,i]]
        print('  (index, first minus second):',changes)
    residues = []
    for q in (4,9):
        # Sections 9–11 and 16. Keep the size-ten term until after substitution.
        L40 = (4*ten[q] - 3*sums[q,4] + 2*sums[q,6] - sums[q,8]) % 5
        modulus = 5*(q*q-1)
        k40 = (1+(q*q-1)*L40)*pow(q,-780,modulus) % modulus
        print(f'L_40({q}) = {L40} mod 5    k_40({q}) = {k40} mod {modulus}')
        residues.append(L40)
    if residues[0] == residues[1]:
        raise RuntimeError('The two-field test did not separate the residues.')
    print('Unequal residues. Apply the two-sequence test in Theorem 12.')


def main():
    if not __debug__:
        raise SystemExit('Use Python without -O. The linear algebra checks use assertions.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='compute all 200 terms')
    parser.add_argument('-j','--jobs',type=int,default=4,help='concurrent counters (default 4)')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('specify at least one worker')
    ten = {q:normalized(q) for q in (4,9)}
    print('L_10 mod 5:',[t%5 for t in ten.values()])
    blocks = matrices()
    report(calculate(blocks,args.jobs,args.full),ten,args.full)


if __name__ == '__main__':
    main()
