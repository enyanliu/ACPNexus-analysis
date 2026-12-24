"""Build the five analysis tables from GEO, the ACPNexus contrast, PRISM and DepMap."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def prepare_screen(geo, contrast):
    screen = geo / "GSE307218" / "GSE307218_TreatmentVsControl"
    prefix = str(screen) + "_ControlNorm_0pt1."
    genes = pd.read_csv(prefix + "rra.txt.gz", sep="\t", index_col=0, keep_default_na=False)
    genes = genes.rename(columns={"id": "Gene", "FDR": "RRA_FDR", "Score": "MAGeCK_LFC"})
    effects = pd.read_csv(prefix + "sgrra.txt.gz", sep="\t", index_col=0, keep_default_na=False)
    reads = pd.read_csv(str(screen) + ".count.txt.gz", sep="\t", keep_default_na=False)
    guides = effects.merge(reads.rename(columns={"sgRNA": "sgrna"}), on=["Gene", "sgrna"],
                           validate="one_to_one").sort_values(["Gene", "sgrna"])
    if len(guides) != 71090 or not set(genes.Gene) <= set(guides.Gene):
        raise ValueError("Incomplete GSE307218 guide coverage")

    batch = geo / "GSE315958" / "GSE315958_STAR_Gene_Counts_batch2.csv.gz"
    samples = [f"OCI-AML3-R_{group}_{i}" for group in ("V", "R1", "R2") for i in (1, 2, 3)]
    counts = pd.read_csv(batch, keep_default_na=False).rename(columns={"Gene_ID": "Gene"})
    counts = counts.groupby("Gene", as_index=False)[samples].sum()
    rna = pd.read_csv(contrast, usecols=["SYMBOL", "log2FoldChange", "padj"],
                      keep_default_na=False, na_values={"padj": ["NA", ""]})
    return {
        "screen": genes[["Gene", "RRA_FDR", "MAGeCK_LFC"]],
        "guides": guides[["Gene", "sgrna", "LFC", "Control", "Treatment"]],
        "expression": rna.rename(columns={"SYMBOL": "Gene"})[["Gene", "log2FoldChange", "padj"]],
        "counts": counts,
    }


def standardize(names):
    return names.str.upper().str.replace("[^A-Z0-9]", "", regex=True)


def prepare_ranks(workbook, depmap):
    response = pd.read_excel(workbook, sheet_name="Fig 1a-c", engine="openpyxl")
    response.columns = ["line", "tissue", "compound", "dose", "lfc"]
    if len(response) != 3008 or set(response.compound) != {"STAMP 51.2"}:
        raise ValueError("Expected the four-dose StAMP51.2 screen")
    response["key"] = standardize(response.line)
    models = pd.read_csv(depmap / "Model.csv", keep_default_na=False,
                         usecols=["ModelID", "StrippedCellLineName"])
    models["key"] = standardize(models.StrippedCellLineName)
    models = models[~models.key.duplicated(keep=False)]
    genes = ["B4GALT5", "ST3GAL5", "UGCG", "CCL5"]
    features = ["B4GALT5 (9334)", "ST3GAL5 (8869)", "UGCG (7357)", "CCL5 (6352)"]
    expr = pd.read_csv(depmap / "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv",
                       usecols=["ModelID", "IsDefaultEntryForModel", *features])
    expr = expr[expr.IsDefaultEntryForModel == "Yes"].rename(columns=dict(zip(features, genes)))
    matched = models.merge(expr, on="ModelID", validate="one_to_one").dropna(subset=genes)
    profiles = response.groupby(["key", "line", "tissue", "dose"], as_index=False).agg(
        lfc=("lfc", "mean"), records=("lfc", "size"))
    unique = profiles.groupby("key")[["tissue", "line"]].nunique().eq(1).all(axis=1)
    cohort = profiles[profiles.key.isin(unique.index[unique])].merge(
        matched, on="key", validate="many_to_one").sort_values(["key", "dose"])
    if cohort.key.nunique() != 713 or not cohort.groupby("ModelID").size().eq(4).all():
        raise ValueError("Unexpected PRISM to DepMap 26Q1 match count")
    repeats = cohort.loc[cohort.records > 1, "key"]
    cohort = cohort[~cohort.key.isin(repeats) & ~cohort.key.isin(["OCIAML3", "K562", "THP1", "KMS11"])]
    doses = cohort.pivot(index="key", columns="dose", values="lfc").sort_index(axis=1)
    if doses.shape != (684, 4) or doses.isna().any().any():
        raise ValueError("Incomplete four-dose profiles in the primary cohort")
    log_dose = np.log(doses.columns.to_numpy(dtype=float))
    effects = -doses.to_numpy()
    integrated = ((effects[:, :-1] + effects[:, 1:]) * np.diff(log_dose) / 2).sum(axis=1)
    info = cohort.drop_duplicates("key").set_index("key").loc[doses.index]
    values = info[genes].copy()
    values["sensitivity"] = integrated / np.ptp(log_dose)
    values[["D1", "D2", "D3", "D4"]] = effects
    ranks = values.rank(method="average")
    codes = pd.factorize(info.tissue, sort=True)[0]
    ranks["block"] = [f"T{i + 1:02d}" for i in codes]
    return ranks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geo", type=Path, help="Parent directory of GSE307218 and GSE315958")
    parser.add_argument("contrast", type=Path, help="OCI_resistant_vs_vehicle unified_gene_evidence.csv")
    parser.add_argument("prism", type=Path, help="PRISM workbook containing Fig 1a-c")
    parser.add_argument("depmap", type=Path, help="DepMap Public 26Q1 directory")
    parser.add_argument("--output", type=Path, default=Path("data"))
    args = parser.parse_args()
    tables = prepare_screen(args.geo, args.contrast)
    tables["sensitivity_ranks"] = prepare_ranks(args.prism, args.depmap)
    args.output.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(args.output / f"{name}.tsv", sep="\t", index=False, na_rep="NA")
        print(name, len(table))


if __name__ == "__main__":
    main()
