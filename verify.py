"""Verify every exported code and, optionally, the two exact pool bounds."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import re

BASE = Path(__file__).resolve().parent

def check(test, detail):
    if not test:
        raise ValueError(detail)

def read(path):
    tok = path.read_text(encoding='ascii').split()
    check(all(re.fullmatch(r'[0-9a-fA-F]{8}', x) for x in tok), path)
    words = [int(x, 16) for x in tok]
    check(len(set(words)) == len(words), f'{path}: duplicates')
    check(all(x.bit_count() == 15 for x in words), f'{path}: weight != 15')
    return words

def hist(words):
    return Counter((x ^ y).bit_count() for x, y in combinations(words, 2))

def verify_codes():
    with (BASE/'index.tsv').open(encoding='ascii', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    main = set(read(BASE/'codes/main.hex'))
    codes, spectra = {}, set()
    for row in rows:
        name = row['id']
        p = BASE/'codes'/f'{name}.hex'
        check(sha256(p.read_bytes()).hexdigest() == row['sha256'], f'{name}: hash')
        words = read(p)
        d = hist(words)
        check(len(words) == 646 and min(d) == 12 and sum(d.values()) == 208335, name)
        check(d == dict(tuple(map(int, field.split(':'))) for field in row['distance_histogram'].split(',')), f'{name}: histogram')
        check(len(set(words)-main) == int(row['replacements_from_main']), f'{name}: overlap')
        spectra.add(tuple(sorted(d.items())))
        codes[name] = words
    check(len(codes) == len(rows) == 56 == len(spectra), 'collection or spectrum count')
    check({p.stem for p in (BASE/'codes').glob('*.hex')} == set(codes), 'index mismatch')
    print(f'{len(codes)} valid 646-word codes; {len(spectra)} different pairwise distance histograms')
    return codes

def verify_tree(L, cliques, tree, weights, scale, target):
    check(all(len(q) == len(set(q)) and all(type(i) is int and 0 <= i < len(L) for i in q)
              and all((L[i]^L[j]).bit_count() < 12 for i,j in combinations(q,2)) for q in cliques), 'invalid conflict clique')
    def visit(pos, score, available):
        node = tree[pos]
        if type(node) is int:
            check(node in available, 'invalid branch')
            incl = {j for j in available if (L[node]^L[j]).bit_count() >= 12}
            pos = visit(pos+1, score+weights[node], incl)
            return visit(pos, score, available-{node})
        cover = [0]*len(L)
        bound = score*scale
        for i,w in node:
            check(type(i) is int and 0 <= i < len(cliques) and type(w) is int and w > 0, 'invalid dual term')
            bound += w
            for j in cliques[i]:
                cover[j] += w
        bound += sum(max(0, scale*weights[j]-cover[j]) for j in available)
        check(bound < scale*target, f'bad bound at node {pos}')
        return pos+1
    check(visit(0,0,set(range(len(L)))) == len(tree), 'tree length')

def verify_pools(codes):
    folder = BASE/'certificates'
    L,Q,T = json.loads((folder/'proof773.json').read_text())
    check(L == sorted(read(folder/'pool773.hex')) and len(L) == 773 and set(codes['main']) <= set(L), 'pool773')
    verify_tree(L,Q,T,[1]*len(L),10**7,647)
    print(f'773-word pool: exact maximum 646 ({len(T)} certificate nodes)')
    far = set(codes['far40'])
    outlier = 0x2D3D740C
    check({tuple(sorted(pair)) for pair in combinations(far,2) if (pair[0]^pair[1]).bit_count()%4}
          == {tuple(sorted((x,outlier))) for x in far if (x^outlier).bit_count()%4}, 'unexpected outlier pairs')
    check(sum(n for d,n in hist(far).items() if d%4) == 58, 'far40: count of non-multiples')
    o = min(far-{outlier})
    span = {0}
    for x in sorted(far-{outlier}):
        if x^o not in span:
            span |= {x^o^y for y in span}
    check(len(span) == 32768, 'far40 affine rank')
    L,E,Q,T = json.loads((folder/'proof921.json').read_text())
    check(L == sorted(read(folder/'pool921.hex')) and len(L) == 921 and far <= set(L), 'pool921')
    check(E == [x for x in L if x^o not in span] and len(E)==70, 'outside-slice classification')
    outside=set(E)
    base=len(E)+1
    verify_tree(L,Q,T,[base+(x in outside) for x in L],10**6,646*base+2)
    print(f'921-word pool: exact maximum 646, with at most one outside-slice word in any 646 ({len(T)} certificate nodes)')

if __name__ == '__main__':
    args=argparse.ArgumentParser()
    args.add_argument('--certificates', action='store_true')
    codes=verify_codes()
    if args.parse_args().certificates:
        verify_pools(codes)
