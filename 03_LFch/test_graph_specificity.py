"""Test outcome overlap in the ACPNexus graph through 31 December 2023."""

import argparse
import csv
import math
import random
import re
import sqlite3
from collections import Counter, defaultdict
from pathlib import Path

QUERY = "acp:9e2f115e19ba3bfcf6d96740"
NECROSIS = "entity:process:47820939102a966dc24c76f5"
TARGETS = ("entity:process:352de5e1be09cad98e6f8e1a", "entity:process:88e06c35aac1d1689d16cf6d")
DRAWS = 50000

SQL = """
SELECT s.node_id AS src, s.label AS peptide, t.node_id AS dst, t.label AS term,
       p.pmid, p.publication_year AS year, a.review_status AS status
FROM acpdb_kgassertion a
JOIN acpdb_kgnode s ON a.source_id = s.node_id
JOIN acpdb_kgnode t ON a.target_id = t.node_id
JOIN acpdb_kgpaper p ON p.document_id = a.document_id
WHERE s.node_type = 'ACP' AND t.node_type IN ('Phenotype', 'Process')
  AND a.relation_type = 'induces' AND a.polarity = 'positive'
  AND EXISTS (SELECT 1 FROM acpdb_kgevidence e WHERE e.assertion_id = a.assertion_id
              AND e.quote_validated = 1 AND trim(e.quote) <> '')
ORDER BY a.assertion_id
"""


def load_edges(database, dates):
    with dates.open(encoding="utf-8-sig", newline="") as stream:
        years = {r["pmid"]: int(r["year"]) for r in csv.DictReader(stream, delimiter="\t")}
    db = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    try:
        edges = [dict(row) for row in db.execute(SQL)]
    finally:
        db.close()
    for edge in edges:
        edge["pmid"] = str(edge["pmid"] or "")
        edge["year"] = int(edge["year"] or years.get(edge["pmid"]) or 9999)
    return [r for r in edges if r["year"] <= 2023]


def compare(edges, variant, drop=None, review=False, exact=True):
    net = defaultdict(set)
    labels, names = {}, {}
    for row in edges:
        if row["pmid"] == drop or (row["status"] == "needs_review" and not review):
            continue
        net[row["src"]].add(row["dst"])
        labels[row["dst"]] = row["term"]
        names[row["src"]] = row["peptide"]
    if NECROSIS not in net.get(QUERY, set()):
        raise ValueError("Missing LFchimera–necrosis assertion in the historical graph")
    pool = sorted(set(net) - {QUERY})
    peers = [p for p in pool if NECROSIS in net[p]]
    outcomes = sorted(set(labels) - net[QUERY])

    def group(peptide):
        degree = len(net[peptide] - {NECROSIS})
        return degree if exact or degree == 0 else 1 + int(math.log2(degree))

    bins = defaultdict(list)
    for p in pool:
        bins[group(p)].append(p)
    sizes = Counter(group(p) for p in peers)
    observed = Counter(t for p in peers for t in net[p] - net[QUERY])
    joint = {p for p in pool if set(TARGETS) <= net[p]}
    observed_joint = len(joint.intersection(peers))

    def members(pattern):
        terms = {t for t in outcomes if re.search(pattern, labels[t], re.I)}
        return {p for p in pool if net[p] & terms}

    mito = members("mitochondrial dysfunction|dysfunction of mitochondria")
    oxidative = members(r"oxidative stress|reactive oxygen species|\bros\b")
    families = {"mito": mito, "ROS_or_oxidative_stress": oxidative, "both": mito & oxidative}
    support = {k: len(v.intersection(peers)) for k, v in families.items()}
    rng = random.Random(20261223)
    hits, broad_hits = Counter(), Counter()
    joint_hits = 0
    for _ in range(DRAWS):
        draw = [p for k, n in sizes.items() for p in rng.sample(bins[k], n)]
        counts = Counter(t for p in draw for t in net[p] if t in observed)
        for term, count in counts.items():
            hits[term] += count >= observed[term]
        joint_hits += len(joint.intersection(draw)) >= observed_joint
        for k, family in families.items():
            broad_hits[k] += len(family.intersection(draw)) >= support[k]

    broad = []
    for k, family in families.items():
        prob = (1 + broad_hits[k]) / (1 + DRAWS)
        broad.append(dict(variant=variant, family=k, eligible=len(family), observed=support[k],
                          peptides="|".join(sorted(names[p] for p in family.intersection(peers))),
                          p=prob, bonferroni3=min(1, 3 * prob)))
    rows = []
    for term in outcomes:
        prob = (hits[term] + 1) / (DRAWS + 1) if observed[term] else 1.0
        rows.append(dict(variant=variant, eligible=len(pool), peers=len(peers), terms=len(outcomes),
                         observed_terms=len(observed), joint=observed_joint,
                         joint_p=(joint_hits + 1) / (DRAWS + 1), B=DRAWS, label=labels[term],
                         target=term, support=observed[term], p=prob))
    rows.sort(key=lambda r: r["p"])
    adjusted = 1.0
    for i in reversed(range(len(rows))):
        adjusted = min(adjusted, rows[i]["p"] * len(rows) / (i + 1))
        rows[i]["BH"] = adjusted
    return rows, broad


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path, help="ACPNexus SQLite snapshot with resolved node IDs")
    parser.add_argument("dates", type=Path, help="TSV of pmid and year for missing dates, earliest print or electronic year")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    edges = load_edges(args.database, args.dates)
    args.output.mkdir(parents=True, exist_ok=True)
    variants = {"base": {}, "exclude_30717309": {"drop": "30717309"},
                "include_needs_review": {"review": True}, "coarsened_degree": {"exact": False}}
    focus, broad = [], []
    for name, options in variants.items():
        rows, families = compare(edges, name, **options)
        if name == "base":
            write(args.output / "kg_candidates.tsv", rows)
        focus.extend(r for r in rows if r["target"] in TARGETS)
        broad.extend(families)
    write(args.output / "kg_specificity.tsv", focus)
    write(args.output / "kg_broad.tsv", broad)


if __name__ == "__main__":
    main()
