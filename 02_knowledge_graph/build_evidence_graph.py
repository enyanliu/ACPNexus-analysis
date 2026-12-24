import argparse
import csv
import json
import sqlite3
from collections import Counter
from pathlib import Path
import html
import re


def clean_abstract(value):
    text = "" if value is None else str(value).strip()
    text = html.unescape(text)
    text = re.sub(r"<br\s*/?>", "\n", text, flags=re.I)
    text = re.sub(r"<[^>]+>", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def find_quote_span(abstract, quote):
    canonical_abstract = clean_abstract(abstract)
    canonical_quote = clean_abstract(quote)
    if not canonical_abstract or not canonical_quote:
        return None
    start = canonical_abstract.casefold().find(canonical_quote.casefold())
    if start < 0:
        return None
    return start, start + len(canonical_quote)


def index(records, key):
    result = {}
    for record in records:
        identifier = record[key]
        if not identifier or identifier in result:
            raise ValueError(f"Missing or duplicate {key}: {identifier}")
        result[identifier] = record
    return result


def read_jsonl(path):
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.strip():
                yield json.loads(line)


def read_snapshot(path):
    db = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    try:
        papers = index(db.execute("SELECT document_id, pmid, abstract FROM acpdb_kgpaper"),
                       "document_id")
        assertions = {}
        evidence = {}
        query = """
            SELECT a.assertion_id, a.document_id, a.source_id, a.target_id,
                   a.relation_type, a.polarity, a.review_status, a.provenance, a.model_name,
                   a.data, s.label AS source_label, s.node_type AS source_type,
                   t.label AS target_label, t.node_type AS target_type,
                   e.evidence_id, e.quote, e.offset_start, e.offset_end, e.quote_validated
            FROM acpdb_kgassertion a
            JOIN acpdb_kgnode s ON s.node_id = a.source_id
            JOIN acpdb_kgnode t ON t.node_id = a.target_id
            JOIN acpdb_kgevidence e ON e.assertion_id = a.assertion_id
            ORDER BY a.assertion_id
        """
        for row in db.execute(query):
            aid, eid = row["assertion_id"], row["evidence_id"]
            if aid in assertions or eid in evidence:
                raise ValueError("Expected one evidence record per assertion in this snapshot")
            assertions[aid] = dict(row, source=row["source_id"], target=row["target_id"],
                                   assertion_provenance=row["provenance"], model=row["model_name"],
                                   prompt_sha256=json.loads(row["data"]).get("prompt_sha256", ""))
            evidence[eid] = dict(row, id=eid)
        counts = {name: db.execute("SELECT COUNT(*) FROM acpdb_kg" + table).fetchone()[0]
                  for name, table in [("snapshot_nodes", "node"), ("snapshot_edges", "edge"),
                                      ("snapshot_assertions", "assertion"), ("snapshot_passages", "ragchunk")]}
        if len(assertions) != counts["snapshot_assertions"]:
            raise ValueError("Missing assertion endpoints or evidence in the snapshot")
        return papers, assertions, evidence, counts
    finally:
        db.close()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("kg", type=Path, help="Extraction directory or resolved ACPNexus SQLite snapshot")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.kg.is_file():
        papers, assertions, evidence, stats = read_snapshot(args.kg)
        stats["graph_papers"] = len(papers)
        validation_field = "quote_validated"
    else:
        data = args.kg / "acp_atlas_kg_20260824" / "data"
        with (args.kg / "article_catalog.csv").open(encoding="utf-8-sig", newline="") as stream:
            papers = index(csv.DictReader(stream), "document_id")
        assertions = index(read_jsonl(data / "assertions.jsonl"), "id")
        evidence = index(read_jsonl(data / "evidence.jsonl"), "id")
        stats = {
            "articles": len(papers),
            "with_abstract": sum(bool(clean_abstract(p["abstract"])) for p in papers.values()),
            "extraction_status": Counter(p["extraction_status"] for p in papers.values()),
        }
        validation_field = "quote_validated_by_extractor"
    stats.update(assertions=len(assertions), evidence=len(evidence),
                 provenance=Counter(a["assertion_provenance"] for a in assertions.values()))
    accepted, rejected = [], []
    for aid, a in assertions.items():
        e = evidence[a["evidence_id"]]
        if e["assertion_id"] != aid or e["document_id"] != a["document_id"]:
            raise ValueError(f"Assertion and evidence identifiers disagree for {aid}")
        p = papers[a["document_id"]]
        span = find_quote_span(p["abstract"], e["quote"])
        if not span or not e[validation_field]:
            reason = "no_catalog_match" if not span else "extractor_validation_missing"
            if span and validation_field == "quote_validated":
                reason = "snapshot_validation_missing"
            rejected.append([aid, e["id"], p["document_id"], reason])
            continue
        accepted.append([aid, e["id"], p["document_id"], p["pmid"], a["source"],
                         a["source_label"], a["source_type"], a["relation_type"], a["target"],
                         a["target_label"], a["target_type"], a["polarity"], a["review_status"],
                         a["assertion_provenance"], a["model"], a["prompt_sha256"],
                         e["offset_start"], e["offset_end"], *span, 1, e["quote"]])
    args.output.mkdir(exist_ok=True, parents=True)
    columns = ["assertion_id", "evidence_id", "document_id", "pmid", "source_id", "source",
               "source_type", "relation_type", "target_id", "target", "target_type", "polarity",
               "review_status", "provenance", "model", "prompt_sha256", "original_start",
               "original_end", "catalog_start", "catalog_end", "quote_validated", "quote"]
    for name, fields, rows in [("verified_assertions", columns, accepted),
                               ("unmatched", columns[:3] + ["reason"], rejected)]:
        with (args.output / (name + ".tsv")).open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(fields)
            writer.writerows(rows)
    nodes = {}
    for row in accepted:
        for i in (4, 8):
            node_id, label, kind = row[i:i + 3]
            if node_id in nodes and nodes[node_id][0] != kind:
                raise ValueError(f"Conflicting types for {node_id}")
            nodes.setdefault(node_id, (kind, set()))[1].add(label)
    with (args.output / "nodes.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["node_id", "type", "labels"])
        for node_id, (kind, labels) in sorted(nodes.items()):
            writer.writerow([node_id, kind, json.dumps(sorted(labels), ensure_ascii=False)])
    stats.update(verified_subgraph_nodes=len(nodes), verified=len(accepted), unmatched=len(rejected))
    if "articles" in stats:
        stats["nodes"] = len(nodes)
    report = json.dumps(stats, indent=2)
    (args.output / "extraction_summary.json").write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
