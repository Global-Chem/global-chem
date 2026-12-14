"""Convert global_chem.tsv into the Global-Chem graph as valid Turtle.

Each name becomes a node with a safe IRI under BASE and keeps its original
text in rdfs:label, so tools that check IRIs (OntoReview, ROBOT, triple
stores) accept the file. Compounds keep their SMILES. Standard library only.

Usage: python global_chem/convert_to_rdf.py   (writes global_chem/graph.ttl)
"""

import csv
import hashlib
import re
import unicodedata
from pathlib import Path

HERE = Path(__file__).resolve().parent
TSV = HERE / 'global_chem.tsv'
OUT = HERE / 'graph.ttl'
CITATION = HERE.parent / 'CITATION.cff'

BASE = 'https://www.chemicalgraphtheory.com/global-chem/'
ONTOLOGY_IRI = BASE.rstrip('/')
VERSION = '1.0.0'
ROOT = 'global-chem'
MISC = 'miscellaenous'  # name used for rows without a category, kept as before


def slug(name):
    """A readable, IRI-safe local name: ASCII letters, digits and hyphens."""
    text = unicodedata.normalize('NFKD', name).encode('ascii', 'ignore').decode()
    text = re.sub(r'[^A-Za-z0-9]+', '-', text).strip('-').lower()
    return text or 'node'


def local_names(names):
    """Slug each name; names whose slugs collide get a short hash of the name."""
    by_slug = {}
    for n in sorted(names):
        by_slug.setdefault(slug(n), []).append(n)
    out = {}
    for s, group in by_slug.items():
        for n in group:
            out[n] = s if len(group) == 1 else f'{s}-{hashlib.sha1(n.encode()).hexdigest()[:6]}'
    return out


def lit(text):
    """A Turtle string literal."""
    return '"' + text.replace('\\', '\\\\').replace('"', '\\"').replace('\n', '\\n') + '"'


def creators():
    """(name, ORCID) pairs from CITATION.cff, without a YAML dependency."""
    people, cur = [], {}
    if not CITATION.exists():
        return people
    for line in CITATION.read_text(encoding='utf-8').splitlines():
        m = re.match(r'\s*-?\s*(family-names|given-names|orcid):\s*"?([^"]+?)"?\s*$', line)
        if not m:
            continue
        key, val = m.groups()
        if key == 'family-names' and cur:
            people.append(cur)
            cur = {}
        cur[key] = val
    if cur:
        people.append(cur)
    return [(f"{p.get('given-names', '')} {p.get('family-names', '')}".strip(), p.get('orcid'))
            for p in people if 'family-names' in p]


def main():
    edges, smiles, roles = set(), {}, {}
    with open(TSV, newline='', encoding='utf-8') as f:
        for row in csv.reader(f, delimiter='\t'):
            if len(row) < 4:
                continue
            name, smi, node, category = row[0], row[1], row[2], row[3] or MISC
            edges.add((name, node))
            edges.add((node, category))
            edges.add((category, ROOT))
            if smi:
                smiles.setdefault(name, smi)
            roles.setdefault(name, set()).add('Compound')
            roles.setdefault(node, set()).add('CompoundList')
            roles.setdefault(category, set()).add('Category')
    roles.setdefault(ROOT, set()).add('Collection')

    nodes = {n for e in edges for n in e}
    ln = local_names(nodes)

    out = [
        '@prefix gc: <%s> .' % BASE,
        '@prefix owl: <http://www.w3.org/2002/07/owl#> .',
        '@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .',
        '@prefix dcterms: <http://purl.org/dc/terms/> .',
        '@prefix vann: <http://purl.org/vocab/vann/> .',
        '',
        '<%s> a owl:Ontology ;' % ONTOLOGY_IRI,
        '    dcterms:title "Global-Chem"@en ;',
        '    dcterms:description "Global-Chem: a graph of common chemical compounds grouped by '
        'the communities and categories that use them, from global_chem.tsv."@en ;',
        '    dcterms:license <https://www.mozilla.org/en-US/MPL/2.0/> ;',
    ]
    for name, orcid in creators():
        if orcid:
            out.append('    dcterms:creator <https://orcid.org/%s> ;' % orcid)
        else:
            out.append('    dcterms:creator %s ;' % lit(name))
    out += [
        '    owl:versionInfo %s ;' % lit(VERSION),
        '    owl:versionIRI <%s/%s> ;' % (ONTOLOGY_IRI, VERSION),
        '    vann:preferredNamespacePrefix "gc" ;',
        '    vann:preferredNamespaceUri "%s" .' % BASE,
        '',
        'gc:connectsTo a owl:ObjectProperty ;',
        '    rdfs:label "connects to"@en ;',
        '    rdfs:comment "Links a compound to the list it appears in, a list to its category, '
        'and a category to the Global-Chem root."@en .',
        '',
        'gc:Compound a owl:Class ; rdfs:label "compound"@en ;',
        '    rdfs:comment "A chemical compound or material listed in Global-Chem."@en .',
        'gc:CompoundList a owl:Class ; rdfs:label "compound list"@en ;',
        '    rdfs:comment "A named list of compounds used by one community."@en .',
        'gc:Category a owl:Class ; rdfs:label "category"@en ;',
        '    rdfs:comment "A category that groups compound lists."@en .',
        'gc:Collection a owl:Class ; rdfs:label "collection"@en ;',
        '    rdfs:comment "The Global-Chem collection as a whole."@en .',
        '',
        'gc:smiles a owl:DatatypeProperty ;',
        '    rdfs:label "SMILES"@en ;',
        '    rdfs:comment "The compound\'s SMILES string as given in global_chem.tsv."@en .',
        '',
    ]
    targets = {}
    for s, o in edges:
        targets.setdefault(s, set()).add(o)
    for n in sorted(nodes, key=lambda x: ln[x]):
        types = ', '.join(['owl:NamedIndividual'] + ['gc:' + r for r in sorted(roles[n])])
        parts = ['a ' + types, 'rdfs:label %s@en' % lit(n)]
        if n in smiles:
            parts.append('gc:smiles %s' % lit(smiles[n]))
        objs = sorted(ln[o] for o in targets.get(n, ()))
        if objs:
            parts.append('gc:connectsTo ' + ', '.join('gc:' + o for o in objs))
        out.append('gc:%s %s .' % (ln[n], ' ;\n    '.join(parts)))
    OUT.write_text('\n'.join(out) + '\n', encoding='utf-8')
    print(f'{len(nodes)} nodes, {len(edges)} connectsTo edges, {len(smiles)} SMILES -> {OUT}')


if __name__ == '__main__':
    main()
