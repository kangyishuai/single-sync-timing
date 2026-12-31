"""Rebuild independent arithmetic checks using only the local package."""
import csv
import io
import json
import re
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def negative(c, d, n):
    """Test c + d sqrt(n) < 0 using exact rationals and the signs first."""
    if d < 0:
        return c < 0 or c*c < d*d*n
    return c < 0 and c*c > d*d*n


def nearest(k, n, offset, bracket):
    """Check the root enclosure is strictly inside the same rounding cell."""
    lo, hi = map(Fraction, bracket)
    z = Fraction(offset)
    half = Fraction(1, 2)
    require(0 < lo <= hi and negative(k-half-n*lo, -z, n)
            and negative(n*hi-k-half, z, n), 'nearest team size')


def check_printed_table(rows, text, bracket):
    """Enclose each typeset six-decimal cell using integer squares."""
    start, end = '% checked examples begin', '% checked examples end'
    require(text.count(start) == text.count(end) == 1, 'typeset table markers')
    block = text.split(start)[1].split(end)[0].strip().splitlines()
    require(len(block) == 4 and len(rows) == 20, 'typeset grid')
    skipped = 0
    one_count = []
    for i, (line, n) in enumerate(zip(block, (200, 400, 800, 1600))):
        require(line.endswith('\\\\'), 'table row')
        cols = [v.strip() for v in line[:-2].split('&')]
        require(len(cols) == 8 and cols[0] == str(n), 'population')
        for j, offset in enumerate(('-0.2', '-0.1', '0.0', '0.1', '0.2')):
            row, displayed = rows[5*i+j], cols[1+j]
            require(row[:2] == [str(n), offset], 'example key')
            nearest(int(row[2]), n, offset, bracket)
            feasible = 2 <= int(row[2]) <= n//8
            if not feasible:
                require(displayed == '---' and row[3] == 'infeasible', 'budget')
                skipped += 1
                continue
            if j == 2:
                one_count.append((n,int(row[2]),int(row[3]),cols[7]))
                require(row[3] == cols[6] and row[3] in ('4', '5'), 'fixed date')
            require(re.fullmatch(r'\.[0-9]{6}', displayed), 'decimal format')
            d = int(displayed[1:])
            low, high, scale = map(int, row[4:7])
            require(0 < low <= high and scale > 0, 'invalid interval')
            require(n*(2*d-1)**2*scale**2 < (2*10**6*low)**2
                    <= (2*10**6*high)**2 < n*(2*d+1)**2*scale**2,
                    'displayed digit outside certified interval')
    require(skipped == 3, 'excluded count')
    return one_count


def main():
    require(__debug__ and sys.version_info[:2] == (3, 12),
            'Run with CPython 3.12, without -O.')
    require(sys.argv[1:] in ([], ['--short']), 'Optional argument: --short')
    with tempfile.TemporaryDirectory() as work:
        env = dict(PATH=os.environ['PATH'], TMPDIR=work, HOME=work)

        def run(name):
            return subprocess.check_output([sys.executable, '-IB', str(HERE/name)],
                                           cwd=work, env=env, timeout=1500)

        prior = run('prior.py').decode('ascii')
        require(prior.strip().endswith('All assertions passed.') and prior.count('count-only optimum divided by n:')==4, 'prior')
        print('Labelled prior checks passed for four instances and three priors.', flush=True)
        roots = json.loads(run('roots.py'))
        require(roots == json.loads((HERE/'roots.json').read_bytes()), 'tie score')
        print('Tie bracket and competing dates checked.', flush=True)
        actual = list(csv.reader(io.StringIO(run('examples.py').decode('ascii'))))
        expected = list(csv.reader(io.StringIO((HERE/'examples.csv').read_text())))
        # Compare integer interval endpoints, ignoring platform-specific print rounding.
        require(len(actual) == len(expected) == 21, 'row count')
        for a, b in zip(actual, expected):
            require(a[:7] == b[:7] and len(a) == len(b) == 9, 'table')
        one_count=check_printed_table(actual[1:], (HERE/'table-source.txt').read_text(), roots['interval'])
        print('Checked all 20 rows, including printed cells and fixed dates.', flush=True)
        sys.path.insert(0,str(HERE))
        from single import verify
        verify(one_count)
        print('Four one-count values and observation dates checked.', flush=True)
        if sys.argv[1:]:
            return
        pair = json.loads(run('pair/certificate.py'))
        require(pair == json.loads((HERE/'pair/cert.json').read_bytes()), 'pair certificate')
        require(Fraction(pair['small']['second']) == Fraction(64721, 2162160)
                and pair['small']['second_positions'] == [[13, 6]], 'runner-up')
        require(pair['tail']['boxes'] == 293 and pair['tail']['worst_lower_millis'] == 707
                and Fraction(pair['tail']['upper']) == Fraction(
                    1176731331726709848505442432574373,34139210575772724688381280256000000),
                'tail certificate')
        print('Two searchers: 293 intervals and 16,256 exact cases checked.', flush=True)
        exhaustive = list(map(int, run('pair/bellman_check.py').split()))
        require(len(exhaustive) == 3 and exhaustive[0] == 16256, 'Bellman audit')
        print('Bellman cross-check: cases, states, ties:', *exhaustive, flush=True)
        sys.path.insert(0, str(HERE/'team'))
        from inclusion import calc
        require(Fraction(calc(18,3,6)[-1])==Fraction(74387433660499,2339491714560000),
                'finite example in Discussion')
        print(run('team/verify.py').decode('ascii').strip())
        print('All checks passed.')


if __name__ == '__main__':
    main()
