import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

DIMENSIONS = ("entity_identification", "relation_type", "polarity", "contextual_consistency", "quotation_support")


LABELS = ("correct", "incorrect", "uncertain")


def cohen_kappa(a, b):
    n = len(a)
    if not n:
        return None, None, None
    po = sum(x == y for x, y in zip(a,b)) / n
    ca, cb = Counter(a), Counter(b)
    pe = sum(ca[label] * cb[label] for label in LABELS) / (n*n)
    return (None if abs(1-pe) < 1e-12 else (po-pe)/(1-pe)), po, pe


def wilson(k, n, z=1.959963984540054):
    if not n:
        return None, None
    p, z2 = k/n, z*z
    middle = (p+z2/(2*n))/(1+z2/n)
    half = z*math.sqrt(p*(1-p)/n+z2/(4*n*n))/(1+z2/n)
    return max(0.,middle-half), min(1.,middle+half)


ROLES=('R1','R2','R3','R4','R5')


def nominal_alpha(pairs):
    if not pairs:
        return None,None,None
    n=len(pairs)
    disagreement=sum(a!=b for a,b in pairs)/n
    counts=Counter(value for pair in pairs for value in pair)
    m=2*n
    expected=(m*m-sum(count*count for count in counts.values()))/(m*(m-1))
    return (None if expected==0 else 1-disagreement/expected),1-disagreement,expected

DIMS = ("entity_identification", "relation_type", "contextual_consistency", "quotation_support")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("ratings", type=Path)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    SOURCE = args.ratings
    OUT = args.output
    with (SOURCE / 'ACPNexus_extraction_quality_statistics.csv').open(encoding='utf-8-sig', newline='') as f:
        source_rows = list(csv.DictReader(f))
    rows = [{k: (None if v in ('', 'NA') else v if k in ('section', 'criterion', 'pair', 'note') else float(v))
             for k, v in r.items()} for r in source_rows]
    grouped = {section: [r for r in rows if r['section'] == section]
               for section in ('consensus_quality', 'independent_reliability', 'pairwise_reliability', 'metadata')}
    assert [len(grouped[s]) for s in ('consensus_quality', 'independent_reliability', 'pairwise_reliability')] == [6, 6, 60]
    meta = {r['criterion']: r for r in source_rows if r['section'] == 'metadata'}
    bundle = json.loads((args.bundle).read_text(encoding='utf-8'))
    for field in ('sample_sha256', 'assignment_sha256'):
        assert meta[field]['note'] == bundle['manifest'][field], field
    ratings = {}
    for role in ROLES:
        date = '2026-10-21' if role == 'R4' else '2026-10-23'
        file = SOURCE / f'ACPNexus_{role}_完成_{date}.json'
        raw = json.loads(file.read_text(encoding='utf-8-sig'))
        assert raw['schema'] == 'acpnexus-review/1' and raw['role'] == role
        for field in ('sample_sha256', 'assignment_sha256'):
            assert raw[field] == bundle['manifest'][field]
        assert raw['convention'] == meta['polarity_convention']['note']
        formal = [r for r in raw['rows'] if r['kind'] == 'main']
        assert len(formal) == 40 and len({r['sample_id'] for r in formal}) == 40
        expected = {a['sample_id']: a['assertion_id'] for a in bundle['assignments']
                    if role in (a['reviewer_1'], a['reviewer_2'])}
        assert {r['sample_id']: r['assertion_id'] for r in formal} == expected
        for r in raw['rows']:
            assert all(r[d] in LABELS for d in DIMENSIONS)
            if any(r[d] != 'correct' for d in DIMENSIONS):
                assert r['notes'].strip()
        ratings[role] = {r['sample_id']: r for r in formal}
    reliability = []
    comparisons = 0
    for d in DIMS:
        pairs = [(ratings[a['reviewer_1']][a['sample_id']][d], ratings[a['reviewer_2']][a['sample_id']][d]) for a in bundle['assignments']]
        alpha, agreement, de = nominal_alpha(pairs)
        source = next(r for r in grouped['independent_reliability'] if r['criterion'] == d)
        assert math.isclose(alpha, source['krippendorff_alpha'], abs_tol=1e-12)
        assert math.isclose(agreement, source['observed_agreement'], abs_tol=1e-12)
        margins = Counter(v for p in pairs for v in p)
        reliability.append({'criterion': d, 'pooled_label_counts': dict(margins), 'disagreeing_assertions': sum(a != b for a, b in pairs), 'alpha': alpha, 'agreement': agreement, 'chance_disagreement': de})
        for r in [r for r in grouped['pairwise_reliability'] if r['criterion'] == d]:
            selected = [a for a in bundle['assignments'] if a['pair'] == r['pair']]
            av = [ratings[a['reviewer_1']][a['sample_id']][d] for a in selected]
            bv = [ratings[a['reviewer_2']][a['sample_id']][d] for a in selected]
            kappa, po, pe = cohen_kappa(av, bv)
            assert len(selected) == r['n'] == 10
            assert math.isclose(po, r['observed_agreement'], abs_tol=1e-12)
            assert (kappa is None and r['cohen_kappa'] is None) or math.isclose(kappa, r['cohen_kappa'], abs_tol=1e-12)
            comparisons += 1
    for r in grouped['consensus_quality']:
        assert r['correct_n'] + r['incorrect_n'] + r['uncertain_n'] == r['n'] == 100
        assert math.isclose(r['correct_n']/r['n'], r['sample_supported_fraction'])
        ci = wilson(r['correct_n'], r['n'])
        assert math.isclose(ci[0], r['sample_wilson_low'], abs_tol=1e-12)
        assert math.isclose(ci[1], r['sample_wilson_high'], abs_tol=1e-12)
    OUT.mkdir(parents=True, exist_ok=True)
    for section, records in grouped.items():
        if section == "metadata":
            continue
        with (OUT / (section + ".csv")).open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, fieldnames=records[0].keys())
            writer.writeheader()
            writer.writerows(r for r in records if r["criterion"] in DIMS)
    print(json.dumps({"assertions": len(bundle["samples"]),
                      "articles": len({r["document_id"] for r in bundle["samples"]}),
                      "pairwise_checks": comparisons, "agreement": reliability}, indent=2))


if __name__ == "__main__":
    main()

