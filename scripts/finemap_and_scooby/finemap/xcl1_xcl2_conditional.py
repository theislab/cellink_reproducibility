import argparse
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import load_cohort, results_dir  # noqa: E402
from hidata_helpers import load_sample2genotype  # noqa: E402
from xcl1_xcl2_read_control import GENES, LEAD, PLINK2, VARIANTS, irnt, ols  # noqa: E402

MAX_PROXY_R2 = 0.8


def export_genotypes(cfg, iids, variant_ids, work):
    keep, extract, prefix = work / "conditional_keep_iids.txt", work / "extract.txt", work / "conditional"
    pd.DataFrame({"a": iids, "b": iids}).to_csv(keep, sep="\t", header=False, index=False)
    pd.Series(sorted(variant_ids)).to_csv(extract, header=False, index=False)
    subprocess.run([PLINK2, "--pfile", cfg["genotype"]["common"]["pgen_prefix"], "--keep", str(keep), "--extract", str(extract),
                    "--export", "A", "--export-allele", str(work / "alt_alleles.txt"), "--memory", "8000",
                    "--out", str(prefix)], check=True, capture_output=True)
    raw = pd.read_csv(f"{prefix}.raw", sep="\t").astype({"IID": str}).set_index("IID")
    raw = raw.drop(columns=["FID", "PAT", "MAT", "SEX", "PHENOTYPE"])
    raw.columns = [c.rsplit("_", 1)[0] for c in raw.columns]
    return raw.fillna(raw.mean())


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", default="ukb_european")
    p.add_argument("--effect-csv", default=None, help="cell types; default: effect_by_celltype output")
    p.add_argument("--eqtl-root", default=None, help="default: results/eqtl")
    p.add_argument("--work-dir", default=None, help="plink2 scratch files")
    p.add_argument("--out", default=None)
    args = p.parse_args()
    cfg = load_cohort(args.cohort)
    supp = Path(args.out).parent if args.out else results_dir("finemap", "_supplementary")
    work = Path(args.work_dir) if args.work_dir else supp / "xcl1_xcl2_read_control"
    work.mkdir(parents=True, exist_ok=True)
    effect_csv = Path(args.effect_csv) if args.effect_csv else supp / "xcl1_xcl2_effect_by_celltype.csv"
    celltypes = sorted(pd.read_csv(effect_csv).celltype.unique())
    eqtl_dir = Path(args.eqtl_root) / args.cohort if args.eqtl_root else results_dir("eqtl", args.cohort)

    indep = []
    for ct in celltypes:
        d = pd.read_parquet(eqtl_dir / ct / "tensorqtl_cis_independent.parquet",
                            filters=[("phenotype_id", "in", list(GENES.values()))])
        indep.append(d.assign(celltype=ct)[["celltype", "phenotype_id", "variant_id"]])
    indep = pd.concat(indep)
    indep["gene"] = indep.phenotype_id.map({v: k for k, v in GENES.items()})

    s2g = load_sample2genotype(cfg)
    pvar = pd.read_csv(cfg["genotype"]["common"]["pgen_prefix"] + ".pvar", sep="\t", comment="#", header=None,
                       usecols=[2, 4], names=["id", "alt"], chunksize=1_000_000)
    want = set(indep.variant_id) | set(VARIANTS)
    alt = pd.concat(c[c.id.isin(want)] for c in pvar).drop_duplicates("id")
    alt.to_csv(work / "alt_alleles.txt", sep="\t", header=False, index=False)
    G = export_genotypes(cfg, s2g.genotype_id.unique(), want, work)

    pcs = pd.read_csv(cfg["genetic_pcs"], sep="\t", dtype={"#FID": str, "IID": str}).set_index("IID")
    pcs = pcs[[f"PC{i}" for i in range(1, 21)]]
    psam = pd.read_csv(cfg["genotype"]["common"]["pgen_prefix"] + ".psam", sep="\t", dtype=str).set_index("IID")
    d2i = dict(zip(s2g.donor_uid, s2g.genotype_id))

    rows = []
    for ct in celltypes:
        a = ad.read_h5ad(Path(cfg["pseudobulk_dir"]) / f"{ct}.agg_mean.h5ad", backed="r")
        a = a[:, list(GENES.values())].to_memory()
        donors = [d for d in a.obs_names.astype(str) if d in d2i and d2i[d] in G.index and d2i[d] in pcs.index
                  and psam.SEX.get(d2i[d]) in ("1", "2")]
        iid = [d2i[d] for d in donors]
        X = a[donors].X
        X = pd.DataFrame(X.toarray() if hasattr(X, "toarray") else np.asarray(X), columns=list(GENES))
        cov = np.column_stack([pcs.loc[iid].to_numpy(float), (psam.loc[iid, "SEX"] == "2").to_numpy(float)])
        g = G.loc[iid]
        for gene in GENES:
            y = irnt(X[gene].to_numpy(float))
            signals = indep.loc[(indep.celltype == ct) & (indep.gene == gene), "variant_id"].tolist()
            for vid, rs in VARIANTS.items():
                b, s, pv = ols(y, g[[vid]].to_numpy(float), cov)
                rows.append(dict(celltype=ct, gene=gene, variant=rs, model="marginal", beta=b[0], se=s[0], pval=pv[0],
                                 n=len(y), conditioned_on=""))
                if vid == LEAD:
                    continue
                b, s, pv = ols(y, g[[vid, LEAD]].to_numpy(float), cov)
                rows.append(dict(celltype=ct, gene=gene, variant=rs, model="conditional on rs61801331", beta=b[0], se=s[0],
                                 pval=pv[0], n=len(y), conditioned_on=LEAD))
                others = [v for v in signals if v != vid and np.corrcoef(g[v], g[vid])[0, 1] ** 2 < MAX_PROXY_R2]
                if others:
                    b, s, pv = ols(y, g[[vid] + others].to_numpy(float), cov)
                    rows.append(dict(celltype=ct, gene=gene, variant=rs, model=f"conditional on {gene} signals",
                                     beta=b[0], se=s[0], pval=pv[0], n=len(y), conditioned_on=";".join(others)))
        print(ct, len(donors), flush=True)
    out = pd.DataFrame(rows)
    path = Path(args.out) if args.out else supp / "xcl1_xcl2_conditional.csv"
    out.to_csv(path, index=False)
    print(out.pivot_table(index=["variant", "celltype"], columns=["gene", "model"], values="pval")
          .map(lambda x: f"{x:.1e}").to_string(), flush=True)
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
