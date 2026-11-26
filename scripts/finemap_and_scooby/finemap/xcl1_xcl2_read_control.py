import argparse
import re
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from cohort_config import load_cohort, restricted_ids, results_dir  # noqa: E402
from hidata_helpers import load_sample2genotype  # noqa: E402

PLINK2 = "/nfs/users/nfs_l/la17/miniforge3/bin/plink2"
QC_CELLS = ("/lustre/scratch124/humgen/projects_v2/cardinal_analysis/analysis/core_dataset/freeze3/barcodes_sets/"
            "NADA_pseudobulk_qced_cells_ct2-UKB.tsv")
GENES = {"XCL1": "ENSG00000143184", "XCL2": "ENSG00000143185"}
WINDOWS = {"XCL2": (168539500, 168546600), "XCL1": (168574000, 168583000)}
LEAD = "1:168544200:A:G"
VARIANTS = {LEAD: "rs61801331", "1:168535779:A:C": "rs77045810", "1:168543115:A:G": "rs145612363"}
PSV_SNPS = [168540884, 168581547, 168581551]
MIN_EDIT_MARGIN = 3


def ref_blocks(pos, cigar):
    blocks, ref = [], pos
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=XD":
            blocks.append((ref, ref + n - 1))
        if op in "M=XDN":
            ref += n
    return blocks


def covers_any(blocks, sites):
    return any(np.any((sites >= a) & (sites <= b)) for a, b in blocks)


def irnt(x):
    return stats.norm.ppf((stats.rankdata(x) - 0.5) / len(x))


def ols(y, g, cov):
    X = np.column_stack([np.ones(len(y)), g, cov])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    dof = len(y) - X.shape[1]
    se = np.sqrt(np.diag(r @ r / dof * np.linalg.inv(X.T @ X)))
    k = g.shape[1]
    return beta[1:1 + k], se[1:1 + k], 2 * stats.t.sf(np.abs(beta[1:1 + k] / se[1:1 + k]), dof)


def locus_genotypes(cfg, iids, out_dir):
    keep = out_dir / "keep_iids.txt"
    pd.DataFrame({"a": iids, "b": iids}).to_csv(keep, sep="\t", header=False, index=False)
    prefix = out_dir / "locus"
    subprocess.run([PLINK2, "--pfile", cfg["genotype"]["common"]["pgen_prefix"], "--keep", str(keep), "--chr", "1",
                    "--from-bp", "168530000", "--to-bp", "168590000", "--export", "A", "--threads", "4",
                    "--memory", "8000", "--out", str(prefix)], check=True, capture_output=True)
    raw = pd.read_csv(f"{prefix}.raw", sep="\t").astype({"IID": str}).set_index("IID")
    raw = raw.drop(columns=["FID", "PAT", "MAT", "SEX", "PHENOTYPE"])
    pvar = pd.read_csv(cfg["genotype"]["common"]["pgen_prefix"] + ".pvar", sep="\t", comment="#", header=None,
                       usecols=[0, 1, 2, 3, 4], names=["chrom", "pos", "id", "ref", "alt"], dtype={"chrom": str},
                       chunksize=500_000)
    pvar = pd.concat(c[(c.chrom == "1") & c.pos.between(168530000, 168590000)] for c in pvar).set_index("id")
    dos = {}
    for col in raw.columns:
        vid, counted = col.rsplit("_", 1)
        # ALT dosage, tensorQTL's allele
        dos[vid] = raw[col] if counted == pvar.at[vid, "alt"] else 2 - raw[col]
    dos = pd.DataFrame(dos)
    return dos.fillna(dos.mean()), pvar


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cohort", default="ukb_european")
    p.add_argument("--reads-dir", default=None, help="BAM read shards; default: --out-dir")
    p.add_argument("--effect-csv", default=None, help="cell types; default: effect_by_celltype output")
    p.add_argument("--out-dir", default=None)
    args = p.parse_args()
    cfg = load_cohort(args.cohort)
    out_dir = Path(args.out_dir) if args.out_dir else results_dir("finemap", "_supplementary", "xcl1_xcl2_read_control")
    out_dir.mkdir(parents=True, exist_ok=True)
    reads_dir = Path(args.reads_dir) if args.reads_dir else out_dir
    effect_csv = Path(args.effect_csv) if args.effect_csv else out_dir.parent / "xcl1_xcl2_effect_by_celltype.csv"

    reads = pd.concat(pd.read_parquet(f) for f in sorted(reads_dir.glob("reads_shard*.parquet")))
    status = pd.concat(pd.read_csv(f) for f in sorted(reads_dir.glob("bam_status_shard*.csv")))
    bad = set(status.loc[status["error"].notna() & (status["error"].astype(str) != ""), "donor_uid"])
    # BAMs truncated, counts disagree
    truncated = restricted_ids("truncated_pools")
    bad |= {d for d in status.donor_uid if any(f"--{p}--" in d for p in truncated)}
    print(f"{status.donor_uid.nunique():,} donor BAMs read, {len(bad)} excluded (unreadable/truncated)", flush=True)
    tagged = reads[reads.GN.isin(GENES) & reads.d_xcl1.notna() & ~reads.donor_uid.isin(bad)]
    is_counted = (tagged.xf >= 0) & ((tagged.xf & 8) > 0)
    tie = tagged.d_xcl1 == tagged.d_xcl2
    ties = pd.DataFrame([dict(reads="all GN-tagged unspliced", n=len(tagged), frac_tie=tie.mean()),
                         dict(reads="multi-mapped (NH>1)", n=int((tagged.NH > 1).sum()), frac_tie=tie[tagged.NH > 1].mean()),
                         dict(reads="counted", n=int(is_counted.sum()), frac_tie=tie[is_counted].mean())])
    ties.to_csv(out_dir / "paralog_ties.csv", index=False)
    print(ties.to_string(index=False), flush=True)
    counted = reads[reads.GN.isin(GENES) & (reads.xf >= 0) & ((reads.xf & 8) > 0) & ~reads.donor_uid.isin(bad)]
    counted = counted.reset_index(drop=True)

    s2g = load_sample2genotype(cfg)
    G, pvar = locus_genotypes(cfg, s2g.genotype_id.unique(), out_dir)
    common = pvar.index[pvar.index.isin(G.columns)]
    maf = G[common].mean() / 2
    common = maf.index[(maf.clip(upper=1 - maf) >= 0.01)]
    sites = np.sort(pvar.loc[common, "pos"].to_numpy())
    print(f"{len(sites)} common variants (MAF>=1%) in the two gene windows", flush=True)

    blocks = [ref_blocks(p_, c) for p_, c in zip(counted.pos, counted.cigar)]
    counted["covers_psv_snp"] = [covers_any(b, np.array(PSV_SNPS)) for b in blocks]
    counted["covers_common_variant"] = [covers_any(b, sites) for b in blocks]
    own = np.where(counted.GN == "XCL1", counted.d_xcl1, counted.d_xcl2)
    other = np.where(counted.GN == "XCL1", counted.d_xcl2, counted.d_xcl1)
    counted["edit_margin"] = other - own
    read_sets = {
        "all counted": np.ones(len(counted), bool),
        "no PSV-SNP": ~counted.covers_psv_snp.to_numpy(),
        "no common variant": ~counted.covers_common_variant.to_numpy(),
        f"paralog margin >={MIN_EDIT_MARGIN}": (counted.edit_margin >= MIN_EDIT_MARGIN).to_numpy(),
    }
    for k, m in read_sets.items():
        counted[k] = m
    kept = pd.DataFrame([dict(read_set=k, gene=g, frac_kept=m[(counted.GN == g).to_numpy()].mean())
                         for k, m in read_sets.items() for g in GENES])
    print(kept.pivot(index="read_set", columns="gene", values="frac_kept").round(3).to_string(), flush=True)

    cells = pd.read_csv(QC_CELLS, sep="\t", header=None, names=["cell", "celltype"])
    donor_prefix = counted.donor_uid.str.rsplit("--", n=1).str[0]
    counted["celltype"] = (donor_prefix + "--" + counted.CB).map(dict(zip(cells.cell, cells.celltype)))
    counted = counted[counted.celltype.notna()]

    pcs = pd.read_csv(cfg["genetic_pcs"], sep="\t", dtype={"#FID": str, "IID": str}).set_index("IID")
    pcs = pcs[[f"PC{i}" for i in range(1, 21)]]
    psam = pd.read_csv(cfg["genotype"]["common"]["pgen_prefix"] + ".psam", sep="\t", dtype=str).set_index("IID")
    d2i = dict(zip(s2g.donor_uid, s2g.genotype_id))
    celltypes = pd.read_csv(effect_csv).celltype.unique()
    read_ok = set(status.donor_uid) - bad
    usable = {d for d, i in d2i.items() if d in read_ok and i in G.index and i in pcs.index
              and psam.SEX.get(i) in ("1", "2")}

    per_donor = []
    for k in read_sets:
        t = counted[counted[k]].groupby(["donor_uid", "GN"]).size().unstack(fill_value=0)
        t = t.reindex(index=sorted(usable), columns=list(GENES), fill_value=0)
        t["g"] = G.loc[t.index.map(d2i), LEAD].round().to_numpy()
        m = t.groupby("g")[list(GENES)].mean()
        per_donor.append(dict(read_set=k, n_AA=int((t.g == 2).sum()), n_AG=int((t.g == 1).sum()), n_GG=int((t.g == 0).sum()),
                              XCL1_fold_AA_vs_GG=m.at[2, "XCL1"] / m.at[0, "XCL1"],
                              XCL2_fold_AA_vs_GG=m.at[2, "XCL2"] / m.at[0, "XCL2"]))
    per_donor = pd.DataFrame(per_donor)
    per_donor.to_csv(out_dir / "fold_change_by_read_set.csv", index=False)
    print(per_donor.round(3).to_string(index=False), flush=True)

    assoc, valid = [], []
    for ct in sorted(celltypes):
        a = ad.read_h5ad(Path(cfg["pseudobulk_dir"]) / f"{ct}.agg_mean.h5ad")
        a.obs_names = a.obs_names.astype(str)
        ac = a.layers["ac"]
        lib = np.asarray(ac.sum(axis=1)).ravel()
        idx = [list(a.var_names).index(GENES[g]) for g in GENES]
        sub = a[:, idx]
        off = pd.DataFrame(np.asarray(sub.X.todense() if hasattr(sub.X, "todense") else sub.X), index=a.obs_names, columns=list(GENES))
        acc = pd.DataFrame(np.asarray(sub.layers["ac"].todense() if hasattr(sub.layers["ac"], "todense") else sub.layers["ac"]),
                           index=a.obs_names, columns=list(GENES))
        donors = pd.Index([d for d in a.obs_names if d in usable])
        c_ct = counted[counted.celltype == ct]
        iid = donors.map(d2i)
        cov = np.column_stack([pcs.loc[iid].to_numpy(float), (psam.loc[iid, "SEX"] == "2").to_numpy(float)])
        libsize = pd.Series(lib, index=a.obs_names).loc[donors].to_numpy()
        bam_all = c_ct.groupby(["donor_uid", "GN"]).size().unstack(fill_value=0).reindex(index=donors, columns=list(GENES), fill_value=0)
        for gname in GENES:
            x, y = acc.loc[donors, gname].to_numpy(), bam_all[gname].to_numpy()
            valid.append(dict(celltype=ct, gene=gname, n_donors=len(donors), official_umis=int(x.sum()), bam_umis=int(y.sum()),
                              frac_donors_exact=float(np.mean(x == y)), pearson_r=float(np.corrcoef(x, y)[0, 1])))
        phenos = {"official (tensorQTL input)": off.loc[donors], "official UMI counts": acc.loc[donors].div(libsize, axis=0)}
        for k in read_sets:
            tab = (c_ct[c_ct[k]].groupby(["donor_uid", "GN"]).size().unstack(fill_value=0)
                   .reindex(index=donors, columns=list(GENES), fill_value=0))
            phenos[f"BAM: {k}"] = tab.div(libsize, axis=0)
        g = G.loc[iid]
        for label, ph in phenos.items():
            for gname in GENES:
                y = irnt(ph[gname].to_numpy(float))
                for vid, rs in VARIANTS.items():
                    b, s, pv = ols(y, g[[vid]].to_numpy(float), cov)
                    assoc.append(dict(celltype=ct, gene=gname, phenotype=label, variant=rs, model="marginal",
                                      beta=b[0], se=s[0], pval=pv[0], n=len(y)))
                    if vid != LEAD:
                        b, s, pv = ols(y, g[[vid, LEAD]].to_numpy(float), cov)
                        assoc.append(dict(celltype=ct, gene=gname, phenotype=label, variant=rs, model="conditional on rs61801331",
                                          beta=b[0], se=s[0], pval=pv[0], n=len(y)))
        print(ct, len(donors), flush=True)

    pd.DataFrame(valid).to_csv(out_dir / "validation_vs_official_counts.csv", index=False)
    kept.to_csv(out_dir / "read_set_fraction_kept.csv", index=False)
    res = pd.DataFrame(assoc)
    res.to_csv(out_dir / "association_by_read_set.csv", index=False)
    lead = res[(res.variant == "rs61801331")].pivot_table(index=["celltype", "gene"], columns="phenotype", values="beta")
    print(lead.round(3).to_string(), flush=True)
    print(pd.DataFrame(valid).round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
