#!/usr/bin/env python3
"""Product-name curation list from funannotate pass 1.

Genes are selected when
  - their symbol is in the manually checked draft -> product from the draft;
  - their symbol is in Gene2Products.need-curating.txt;
  - their symbol is not in funannotate's curated name list (--curated ncbi_cleaned_gene_products.txt):
    funannotate then keeps the hit's raw text as product, mostly eggNOG's orthogroup description (a GO
    term, a domain description, a truncated phrase; it lists these in Gene2Products.new-names-passed.txt
    for review), different on each copy of the symbol;
  - their product is a GO term / eggNOG description / truncated name (patterns below), or
  - their product is 'hypothetical protein' while they carry a symbol.
Selected genes (other than draft ones) are looked up in UniProt by symbol (funannotate's '_N' suffix
removed): reviewed entries of any organism, human entry first, else the highest annotation score. An entry
whose current symbol is the symbol is taken; otherwise an entry listing it as a former/alternative symbol
(eggNOG uses old symbols: SLMO2 = PRELID3B), when those entries are one gene, and the gene takes the current
symbol. The recommended name becomes the product (action 'fix'), so every copy of a symbol gets the same
product; a gene renamed to a symbol other genes keep from funannotate's curated list gets their product.
Without an entry the gene becomes 'hypothetical protein' without a symbol (action 'remove'). Lookups are
cached in a JSON file; UniProt is queried 50 symbols at a time.

Genes whose product table2asn had to rewrite (its *.fixedproducts list, optional 6th argument; both
table2asn's 'gnl|ncbi|ID.tN' lines and funannotate tbl2asn's tab lines ending in the gene ID) are
selected as well, so the GFF3/GenBank and the .sqn keep the same product.

Symbols on the need-curating list are looked up in UniProt like the others. The optional draft file
(symbol, product, current product, notes; a missing file means none) gives manually checked products: a gene
with that symbol gets the product, selected or not; with a current product, only genes whose product is
exactly that one.

Products that are exactly a GO term name or an InterPro domain/repeat/site name (go.obo, interpro.tsv of
the funannotate database) are selected as well. When the two files are given they must exist.

With --lookup-all every other gene with a symbol is looked up as well (strategy 'full'): a reviewed
entry gives its recommended name (action 'fix', only when it differs from the current product); without
one the gene keeps funannotate's product and symbol (no row).

Reproducibility: every symbol already in the cache is answered from the cache, so a rerun with the cache
of an earlier run gives the same names. Caches written before former symbols were tried (no '#format' 2)
are queried again, unless --offline. The UniProt release of each lookup (X-UniProt-Release header)
is recorded in the cache under '#uniprot_release'. With --offline no query is made and a symbol
missing from the cache stops the run.

usage: curate_products.py [--offline] [--lookup-all] [--curated ncbi_cleaned_gene_products.txt]
       annotations.txt need-curating.txt product_fix_draft.tsv cache.json out.tsv [x.fixedproducts|NONE] [go.obo interpro.tsv]
out.tsv: gene, symbol (new symbol when renamed), old_product, new_product, action (fix|remove), source
"""
import collections
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

OFFLINE = '--offline' in sys.argv
LOOKUP_ALL = '--lookup-all' in sys.argv
argv = [x for x in sys.argv if x not in ('--offline', '--lookup-all')]
# --curated FILE: funannotate's curated name list (ncbi_cleaned_gene_products.txt of its database)
CURATED = None
if '--curated' in argv:
    i = argv.index('--curated')
    cur_list = argv[i + 1]
    del argv[i:i + 2]
    if not os.path.exists(cur_list):
        sys.exit(f'ERROR: {cur_list} not found (ncbi_cleaned_gene_products.txt of the funannotate database)')
    CURATED = {}
    for l in open(cur_list):
        if not l.startswith('#') and '\t' in l:
            k, v = l.rstrip('\n').split('\t', 1)
            CURATED.setdefault(k, v)
ann_p, need_p, draft_p, cache_p, out_p = argv[1:6]
BAD = re.compile(r'(^(positive |negative )?regulation of|activity$|^Belongs to|process$|development$|^response to|'
                 r'binding$|signaling pathway$|^cellular|organization$|assembly$|homeostasis$|differentiation$|'
                 r'transport$|^with |\band$|_|^[^A-Za-z]*$|'
                 # funannotate name-cleaning artefacts: 'gene' replaced by 'protein' inside words,
                 # dropped words, truncation, InterPro domain descriptions, GO phrases
                 r'\w+protein\w+|\bprotein(?!s\b|ase|aceous|uria)\w+|\bous\b|^Domain (first found|present) in|\.,|\.$|^antigen processing|'
                 r'^[A-Za-z]+(-[A-Za-z]+)+$|identity$|^maintenance of|\([A-Z][a-z]+ [a-z]+\)$|'
                 # funannotate shortenings: 'sub'/'super' for subfamily/superfamily, lost hyphen in 'ATP-dependent'
                 r'\bsub\b|\bsuper\b|(?-i:[A-Z]{2,}dependent)|'
                 # eggNOG sentences and GO-term fragments (NCBI SUSPECT_PRODUCT_NAMES)
                 r'\b(is|are|stimulates|regulates|catalyzes|plays)\b|^ligand for|activity,|acting on|'
                 r'^structural constituent|'
                 # clone / model IDs, stray single letters left by name cleaning, lowercase descriptions
                 r'^[A-Z]{2,5}\d{4,}(-P[A-Z])?$|\bch\d+-\d+|(?-i:\sy\s)|(?-i:\sy$)|\bue$| -[a-z]|'
                 # front of the name dropped ('and calponin y' for LRCH1; NCBI SUSPECT_PRODUCT_NAMES FATAL)
                 r'(?-i:^(and|or|of) )|'
                 # InterPro / Pfam domain descriptions instead of protein names
                 r'\b(repeats?|domains?|motifs?)$|, outliers|^(domain|family) (with|of|abundant)|^protein family|'
                 r'^a receptor for|other proteins$|-like proteins$|\bfor \(|^(?-i:[A-Z0-9]{2,8})$|'
                 r'^(?-i:[A-Z]{2,}\d+) protein$|'
                 # eggNOG descriptions led by a lowercase symbol, truncated or lowercase UniProt names
                 r'^(?-i:[a-z]+\d+ )|\bp300 CBP|^regulator of|^uncharacterized protein|substrate in neurons$)', re.I)
# products that are exactly a GO term name or an InterPro domain/repeat/site/superfamily name describe
# a function or a domain, not the protein (optional 7th/8th arguments: go.obo, interpro.tsv from the
# funannotate database; InterPro families are left alone, they are often valid protein names)
TERMS = set()
for p in argv[7:9]:
    if not os.path.exists(p):
        sys.exit(f'ERROR: {p} not found (go.obo / interpro.tsv of the funannotate database)')
if len(argv) > 7:
    TERMS |= {l[6:].strip().lower() for l in open(argv[7]) if l.startswith('name: ')}
if len(argv) > 8:
    for l in open(argv[8]):
        f = l.rstrip('\n').split('\t')
        if len(f) > 2 and f[1] in ('Domain', 'Repeat', 'Homologous_superfamily', 'Conserved_site', 'Active_site',
                                    'Binding_site', 'PTM'):
            TERMS.add(f[2].strip().lower())
fixed_by_table2asn = set()
if len(argv) > 6 and os.path.exists(argv[6]):
    for l in open(argv[6]):
        m = re.search(r'gnl\|ncbi\|([^.\s]+)\.t\d+', l)
        if m:
            fixed_by_table2asn.add(m.group(1))
        elif l.startswith('Changed') and '\t' in l:
            # funannotate's tbl2asn *.fixedproducts: message, old product, location, gene ID
            fixed_by_table2asn.add(l.rstrip('\n').split('\t')[-1].strip())
need = {l.split('\t')[0] for l in (open(need_p) if os.path.exists(need_p) else []) if not l.startswith('#') and l.strip()}
draft = collections.defaultdict(list)    # symbol -> [(product, current product or None)]
for l in (open(draft_p) if os.path.exists(draft_p) else []):
    if not l.startswith('#') and l.strip():
        f = l.rstrip('\n').split('\t') + ['']
        draft[f[0]].append((f[1], f[2] or None))
cache = json.load(open(cache_p)) if os.path.exists(cache_p) else {}
# caches without '#format' 2 hold only entries found by their current symbol (former symbols not tried): queried
# again, unless --offline (then used as they are)
if cache.get('#format') != 2 and not OFFLINE:
    cache = {}
cache['#format'] = 2


def recommended(names):
    """UniProt recommended name, in NCBI style, as table2asn would rewrite it ('Probable X'/'Uncharacterized X'
    -> 'putative X'; 'ribonucleoprotein protein X' -> 'ribonucleoprotein X')."""
    # UniProt lists alternative names as trailing ' (...)' / ' [...]' groups; parentheses inside the
    # recommended name ('Cap-specific mRNA (nucleoside-2'-O-)-methyltransferase 2') are kept
    n = names.strip()
    while n and n[-1] in ')]':
        depth, i = 0, len(n) - 1
        while i >= 0:                       # opening bracket of the trailing group (any nesting)
            depth += n[i] in ')]'
            depth -= n[i] in '(['
            if depth == 0:
                break
            i -= 1
        if i <= 0 or n[i - 1] != ' ':
            break
        n = n[:i].rstrip()
    n = re.sub(r'\b(\w*protein) protein\b', r'\1', n)
    return re.sub(r'^(Probable|Uncharacterized|Putative) ', 'putative ', n)


# UniProt REST queries: at most 2 a second; a failed one is retried after 10, 30, 60, 120 and 240 s
# (or UniProt's Retry-After), about 8 min in all
QUERY_GAP = 0.5
RETRY_WAITS = (10, 30, 60, 120, 240)
last_query = 0.0


BATCH = 50     # symbols per UniProt query


def query(what, url):
    global last_query
    err = None
    for wait in RETRY_WAITS + (None,):
        time.sleep(max(0.0, last_query + QUERY_GAP - time.time()))
        last_query = time.time()
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read().decode(), r.headers.get('X-UniProt-Release')
        except Exception as e:
            err = e
            if wait is None:
                break
            after = getattr(e, 'headers', None) and e.headers.get('Retry-After')
            time.sleep(int(after) if after and after.isdigit() else wait)
    raise SystemExit(f'UniProt lookup failed for {what} after {len(RETRY_WAITS) + 1} tries: {err}')


def best(rows):
    """Human entry first, else any organism; highest annotation score."""
    rows = [r for r in rows if r[4] == '9606'] or rows
    return sorted(rows, key=lambda r: -float(r[5] or 0))[0]


def resolve(sym, rows):
    """Reviewed entries whose current symbol is sym; else entries listing sym as a former/alternative symbol,
    when they are one gene (human entries first). None when there is no such entry, or several genes."""
    s = sym.lower()
    prim = [r for r in rows if r[1].lower() == s]
    if prim:
        r, via = best(prim), 'symbol'
    else:
        syn = [r for r in rows if s in (x.lower() for x in r[2].split())]
        syn = [r for r in syn if r[4] == '9606'] or syn
        if not syn or len({r[1] for r in syn}) > 1:
            return None
        r, via = best(syn), 'former symbol'
    return {'acc': r[0], 'symbol': r[1], 'name': recommended(r[3]), 'raw': r[3], 'taxid': r[4], 'via': via}


def fetch(syms):
    """Look up every symbol not yet in the cache: reviewed entries of any organism whose current or former
    symbols include it, BATCH symbols per query (UniProt stream endpoint, no paging)."""
    todo = sorted({s for s in syms if s and s not in cache})
    if todo and OFFLINE:
        raise SystemExit(f'ERROR: {len(todo)} symbols are not in the UniProt cache and --offline is set '
                         f'(uniprot_offline): {", ".join(todo[:5])}')
    for i in range(0, len(todo), BATCH):
        chunk = todo[i:i + BATCH]
        q = '(' + ' OR '.join('gene_exact:"' + s.replace('"', '') + '"' for s in chunk) + ') AND reviewed:true'
        url = ('https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession,gene_primary,gene_synonym,'
               'protein_name,organism_id,annotation_score&query=' + urllib.parse.quote(q))
        txt, rel = query(f'symbols {chunk[0]}..{chunk[-1]}', url)
        if rel and rel not in cache.setdefault('#uniprot_release', []):
            cache['#uniprot_release'].append(rel)
        rows = [r.split('\t') for r in txt.strip().split('\n')[1:] if r]
        for s in chunk:
            cache[s] = resolve(s, rows)
        print(f'UniProt: {min(i + BATCH, len(todo))}/{len(todo)} symbols', file=sys.stderr, flush=True)


def uniprot(sym):
    return cache.get(sym)


genes = collections.OrderedDict()
hd = None
for l in open(ann_p):
    f = l.rstrip('\n').split('\t')
    if hd is None:
        hd = {k: i for i, k in enumerate(f)}
        continue
    if f[hd['Feature']] != 'mRNA':
        continue
    g = f[hd['GeneID']]
    if g not in genes:
        genes[g] = (f[hd['Name']], re.sub(r', variant \d+$', '', f[hd['Product']]))

def in_curated(sym):
    """funannotate's test: the symbol (or its lowercase form) is in its curated list."""
    return bool(sym) and (sym in CURATED or sym.lower() in CURATED)


def fallback(base):
    """funannotate kept the raw hit text as product: symbol not in its curated list."""
    return CURATED is not None and bool(base) and not in_curated(base)


def selected(g, n, p, base):
    return (base in need or BAD.search(p) or p.lower() in TERMS or (p == 'hypothetical protein' and n)
            or g in fixed_by_table2asn or fallback(base))


# products of genes with a curated-list symbol, not curated here: a gene renamed to such a symbol gets the
# same product (one product per symbol)
kept = collections.defaultdict(set)
for g, (n, p) in genes.items():
    base = re.sub(r'_\d+$', '', n)
    if in_curated(base) and not selected(g, n, p, base) and not draft.get(base):
        kept[base].add(p)

fetch(re.sub(r'_\d+$', '', n) for g, (n, p) in genes.items()
      if n and (LOOKUP_ALL or selected(g, n, p, re.sub(r'_\d+$', '', n))))

cnt = collections.Counter()
with open(out_p, 'w') as o:
    o.write('gene\tsymbol\told_product\tnew_product\taction\tsource\n')
    for g, (n, p) in genes.items():
        base = re.sub(r'_\d+$', '', n)
        own = next((new for new, cur in draft.get(base, []) if cur in (None, p)), None)
        if own is not None:
            o.write(f'{g}\t{n}\t{p}\t{own}\tfix\tdraft (manual check)\n')
            cnt['fix_draft'] += 1
            continue
        if not selected(g, n, p, base):
            if LOOKUP_ALL and base:
                hit = uniprot(base)
                if not hit:
                    cnt['all_no_entry_kept'] += 1
                elif hit['name'] == p:
                    cnt['all_same_name'] += 1
                else:
                    o.write(f"{g}\t{n}\t{p}\t{hit['name']}\tfix\tUniProt {hit['acc']} (taxid {hit['taxid']}; lookup all)\n")
                    cnt['all_fix_uniprot'] += 1
            continue
        cnt['selected_fallback' if fallback(base) else 'selected_other'] += 1
        hit = uniprot(base) if base else None
        if not hit:
            o.write(f'{g}\t{n}\t{p}\thypothetical protein\tremove\tno reviewed UniProt entry for symbol\n')
            cnt['remove'] += 1
            continue
        src = f"UniProt {hit['acc']} (taxid {hit['taxid']})"
        sym, new = n, hit['name']
        if hit['via'] == 'former symbol':
            sym = hit['symbol']
            src += f'; former symbol {base}, current {sym}'
            cnt['fix_uniprot_former_symbol'] += 1
            if len(kept.get(sym, ())) == 1:
                new = next(iter(kept[sym]))
                src += f'; product of the other {sym} genes'
                cnt['product_of_other_genes'] += 1
        else:
            cnt['fix_uniprot'] += 1
        o.write(f'{g}\t{sym}\t{p}\t{new}\tfix\t{src}\n')
json.dump(cache, open(cache_p, 'w'), indent=0)
print(dict(cnt))
