import argparse
import csv
from pathlib import Path
parser = argparse.ArgumentParser()
parser.add_argument('verified_assertions', type=Path)
parser.add_argument('contrasts', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
UP = args.contrasts
OUT = args.output
OUT.mkdir(parents=True, exist_ok=True)

def rows(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))

def write(path, records):
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), delimiter='\t')
        writer.writeheader()
        writer.writerows(records)
aa = rows(args.verified_assertions, '\t')
ids = ['assertion:93d25dd1fcf860ee680a22c2', 'assertion:1da42bebe41d6e935a68bf0f', 'assertion:477c86dd9e52a06f6f6f4ba4', 'assertion:5475b45bd0d75562b7a73dca']
evidence = [r for r in aa if r['assertion_id'] in ids]
assert len(evidence) == 4 and {r['assertion_id'] for r in evidence} == set(ids)
dates = {'30717309': {'date': '2019-02-01', 'source': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC6406555/'}, '36626098': {'date': '2023-01-10', 'source': 'https://doi.org/10.1007/s10534-022-00484-4'}, '39937008': {'date': '2025-02-03', 'source': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC11817516/'}}
for r in evidence:
    assert r['quote_validated'] == '1' and r['quote'].strip()
    r['verified_publication_date'] = dates[r['pmid']]['date']
    r['date_source'] = dates[r['pmid']]['source']
    assert r['verified_publication_date'] <= '2023-12-31' and r['pmid'] != '39937008'
    assert r['review_status'] == 'auto_extracted'
lf = next((r for r in evidence if r['pmid'] == '36626098'))
tp = next((r for r in evidence if r['pmid'] == '30717309' and r['target'] == 'necrosis'))
ros = next((r for r in evidence if 'oxidative stress' in r['target']))
mito = next((r for r in evidence if 'mitochondrial dysfunction' in r['target']))
assert lf['target_id'] == tp['target_id']
assert tp['source_id'] == ros['source_id'] == mito['source_id']
cols = ['assertion_id', 'source_id', 'source', 'relation_type', 'target_id', 'target', 'pmid', 'verified_publication_date', 'date_source', 'quote', 'quote_validated', 'review_status', 'provenance']
write(OUT / 'LFch_pre2024_graph_evidence.tsv', [{k: r[k] for k in cols} for r in evidence])
terms = {'hsa00190', 'hsa00480', 'GO:0006979', 'GO:0006695', 'GO:0006749'}
programs = []
genes = []
markers = {'GPX4', 'GCLC', 'GCLM', 'GSR', 'GSS', 'GPX1', 'GSTP1', 'HMOX1', 'NQO1', 'TXNRD1', 'NFE2L2', 'AIFM1', 'ENDOG'}
for model in ['MM1R', 'MM1S', 'RPMI8226']:
    name = 'LFch_' + model + '_vs_control'
    for coll in ['GO_BP', 'KEGG']:
        fn = 'GSEA_' + coll + '_FDR005.csv'
        up = UP / name / 'Enrichment_v2/tables' / fn
        sig = {r['ID'] for r in rows(up)}
        allp = UP / name / 'Enrichment_v2/tables' / ('GSEA_' + coll + '_all.csv')
        for r in rows(allp):
            if r['ID'] in terms:
                programs.append({'model': model, 'collection': coll, 'ID': r['ID'], 'Description': r['Description'], 'NES': r['NES'], 'p.adjust': r['p.adjust'], 'formal_FDR005': r['ID'] in sig, 'core_enrichment': r.get('core_enrichment', '')})
    gp = UP / name / 'Atlas_Final/tables/unified_gene_evidence.csv'
    for r in rows(gp):
        if r.get('SYMBOL') in markers:
            genes.append({'model': model, **{k: r.get(k, '') for k in ['SYMBOL', 'ENTREZID', 'log2FoldChange', 'stat', 'padj', 'regulation']}})
assert len(programs) == 15 and len({(r['model'], r['ID']) for r in programs}) == 15
write(OUT / 'LFch_program_evidence.tsv', programs)
write(OUT / 'LFch_marker_evidence.tsv', genes)
loo = rows(OUT / 'interaction_leave_one_out.csv')
summary = []
for c in ['RPMI8226_minus_MM1R', 'RPMI8226_minus_MM1S', 'MM1S_minus_MM1R']:
    for prog in ['Glutathione_metabolism', 'Oxidative_phosphorylation', 'Response_to_oxidative_stress']:
        rr = [r for r in loo if r['comparison'] == c and r['program'] == prog]
        assert len(rr) == 18 and len({r['omitted_sample'] for r in rr}) == 18
        summary.append({'comparison': c, 'program': prog, 'refits': len(rr), 'directions': ';'.join(sorted({r['Direction'] for r in rr})), 'max_BH_9tests': max((float(r['BH_across_9_directional_tests']) for r in rr))})
write(OUT / 'LFch_interaction_robustness_summary.tsv', summary)
results = rows(OUT / 'LFch_interaction_gene_sets.csv')
assert len(results) == 9
for r in results:
    z = next((x for x in summary if (x['comparison'], x['program']) == (r['comparison'], r['program'])))
    r.update({'leave_one_out_refits': z['refits'], 'leave_one_out_directions': z['directions'], 'leave_one_out_max_BH_9tests': z['max_BH_9tests']})
write(OUT / 'LFch_interaction_and_sensitivity.tsv', results)
print('Assertions:', len(evidence), 'Enrichment rows:', len(programs), 'Tests:', len(results), 'Refit rows:', len(loo))
