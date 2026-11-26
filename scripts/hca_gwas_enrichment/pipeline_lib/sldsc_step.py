from __future__ import annotations

import gzip
import logging
import os
import re as _re
import shutil
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import anndata as ad
import pandas as pd

from cellink.tl.external import (
    compute_celltype_programs,
    compute_ld_scores_with_annotations_from_bimfile,
    configure_ldsc_runner,
    estimate_celltype_specific_heritability,
    generate_sldsc_genesets,
    make_annot_from_bimfile,
    preprocess_for_sldsc,
)

from .io_utils import lognorm_copy

logger = logging.getLogger(__name__)

FLAVORS = ("binary", "continuous_specificity", "continuous_sclinker")
# LDSC-SEG all-genes control annotation
CONTROL = "control"
CHROMOSOMES = tuple(range(1, 23))
REFERENCE_BUILD = "GRCh37"
WINDOW_BP = 100_000
TOP_FRAC = 0.10
SCLINKER_SUFFIX = "_Ltype"


def _safe_ct_name(s: str) -> str:
    s = str(s).strip().replace(" ", "_").replace("(", "_").replace(")", "_")
    return _re.sub(r"[^\w\.\+\-]+", "_", s)


def ldsc_runner(singularity_image: str):
    return configure_ldsc_runner(config_dict={
        "execution_mode": "singularity", "singularity_image": singularity_image,
        "ldsc_command": "/ldsc/ldsc.py", "make_annot_command": "/ldsc/make_annot.py",
        "munge_command": "/ldsc/munge_sumstats.py",
    })


def specificity_scores(adata: ad.AnnData) -> tuple[ad.AnnData, pd.DataFrame]:
    """Specificity (genes x cell types) on GRCh37 gene annotation, as 1000G is GRCh37."""
    adata = ad.AnnData(X=adata.X, obs=adata.obs.copy(), var=adata.var.copy())
    adata.var["gene"] = adata.var_names
    adata_filtered, _mean_expr, specificity = preprocess_for_sldsc(
        adata,
        celltype_col="cell_type",
        log_transform=True,
        filter_protein_coding=True,
        filter_expressed=True,
        filter_mhc=True,
        mhc_chr="6",
        mhc_start=25_000_000,
        mhc_end=34_000_000,
        fetch_annotation=True,
        genome_build=REFERENCE_BUILD,
        gene_identifier_mode="name",
        remove_version_suffix=True,
        gene_col="gene",
        inplace=False,
    )
    return adata_filtered, specificity


def write_binary_genesets(specificity: pd.DataFrame, adata_filtered: ad.AnnData, out_dir: Path) -> None:
    """Top-10% specificity gene sets, one .GeneSet per cell type."""
    tmp = Path(str(out_dir) + ".part")
    if tmp.exists():
        shutil.rmtree(tmp)
    generate_sldsc_genesets(
        specificity, adata_filtered, out_dir=tmp, top_frac=TOP_FRAC, gene_col="gene", accession_col=None,
        remove_version_suffix=True, include_control=True, overwrite=False,
    )
    if Path(out_dir).exists():
        shutil.rmtree(out_dir)
    tmp.rename(out_dir)


def sclinker_genescores(adata: ad.AnnData) -> pd.DataFrame:
    """sc-linker cell-type programs (Wilcoxon one-vs-rest) on log-normalized counts."""
    normed = lognorm_copy(adata)
    del normed.layers["counts"]
    results = compute_celltype_programs(
        normed, celltype_col="cell_type", min_cells_per_type=10, use_raw=False, method="wilcoxon", save=False,
    )
    return results["genescores"].rename(
        columns=lambda c: c[: -len(SCLINKER_SUFFIX)] if c.endswith(SCLINKER_SUFFIX) else c
    )


def flavor_inputs(flavor: str, prep_dir: Path) -> tuple[list[tuple[str, str]], pd.DataFrame | None]:
    """[(cell type, safe name)] and the per-gene scores a flavor's annotations use."""
    prep_dir = Path(prep_dir)
    if flavor == "binary":
        names = sorted(p.name[: -len(".GeneSet")] for p in (prep_dir / "genesets_binary").glob("*.GeneSet"))
        return [(n, n) for n in names if n != "Control"], None
    if flavor == CONTROL:
        return [("Control", "Control")], None
    if flavor == "continuous_specificity":
        scores = pd.read_csv(prep_dir / "specificity_scores.csv", index_col=0)
    elif flavor == "continuous_sclinker":
        scores = pd.read_csv(prep_dir / "sclinker_genescores.csv", index_col=0)
    else:
        raise ValueError(f"Unknown flavor: {flavor}")
    return [(c, _safe_ct_name(c)) for c in sorted(scores.columns)], scores


def ld_prefix(prep_dir: Path, flavor: str, ct_safe: str) -> str:
    return str((Path(prep_dir) / f"cts_{flavor}_ldscores" / f"ld_{ct_safe}.").resolve())


def ld_complete(prefix: str, chrom: int) -> bool:
    return os.path.isfile(f"{prefix}{chrom}.l2.ldscore.gz") and os.path.isfile(f"{prefix}{chrom}.l2.M_5_50")


def compute_annot_and_ldscore(
    flavor, ct, ct_safe, chrom, scores, geneset_dir, plink_dir, plink_prefix, gene_coords_file, prefix, runner,
) -> bool:
    """One (cell type, chromosome) annotation + LD-score job; retries transient container failures."""
    if ld_complete(prefix, chrom):
        return True
    annot_file = f"{prefix}{chrom}.annot.gz"
    bim = os.path.join(plink_dir, f"{plink_prefix}{chrom}.bim")
    if flavor in ("binary", CONTROL):
        annot_kwargs = dict(gene_set_file=str(Path(geneset_dir) / f"{ct_safe}.GeneSet"), runner=runner)
    else:
        annot_kwargs = dict(scores=scores[ct], score_agg="max")
    for attempt in range(3):
        try:
            make_annot_from_bimfile(
                bimfile=bim, annot_file=annot_file, gene_coord_file=gene_coords_file, windowsize=WINDOW_BP,
                gene_coord_genome_build=REFERENCE_BUILD, bim_genome_build=REFERENCE_BUILD, **annot_kwargs,
            )
            compute_ld_scores_with_annotations_from_bimfile(
                bfile_prefix=os.path.join(plink_dir, f"{plink_prefix}{chrom}"),
                annot_file=annot_file, out_prefix=f"{prefix}{chrom}",
                ld_wind_cm=1.0, print_snps=None, thin_annot=False, maf_min=None, yes_really=True,
                run=True, runner=runner,
            )
            return True
        except Exception as exc:
            logger.warning(f"[{flavor}] chr{chrom} {ct}: attempt {attempt + 1}/3 failed: {exc}")
            time.sleep(10 * (attempt + 1))
    return False


def run_ldscore_part(
    flavor, prep_dir, gene_coords_file, plink_dir, plink_prefix, runner,
    part=0, nparts=1, threads=8, chromosomes=CHROMOSOMES,
) -> None:
    """Computes the missing items i with i % nparts == part; raises if any item fails."""
    cts, scores = flavor_inputs(flavor, prep_dir)
    (Path(prep_dir) / f"cts_{flavor}_ldscores").mkdir(parents=True, exist_ok=True)
    items = [(c, s, k) for c, s in cts for k in chromosomes]
    mine = [it for i, it in enumerate(items)
            if i % nparts == part and not ld_complete(ld_prefix(prep_dir, flavor, it[1]), it[2])]
    logger.info(f"[{flavor}] part {part}/{nparts}: {len(mine)} of {len(items)} items to run, {threads} threads")
    geneset_dir = Path(prep_dir) / "genesets_binary"
    failed = []
    with ThreadPoolExecutor(max_workers=threads) as ex:
        futs = {ex.submit(compute_annot_and_ldscore, flavor, c, s, k, scores, geneset_dir, plink_dir, plink_prefix,
                          gene_coords_file, ld_prefix(prep_dir, flavor, s), runner): (c, k) for c, s, k in mine}
        for n, fut in enumerate(as_completed(futs), 1):
            if not fut.result():
                failed.append(futs[fut])
            if n % 10 == 0 or n == len(mine):
                logger.info(f"[{flavor}] {n}/{len(mine)} items done, {len(failed)} failed")
    if failed:
        raise RuntimeError(f"[{flavor}] LD scores failed for {len(failed)} items: {failed[:10]}")


def _drop_unread_files(prep_dir: Path, flavor: str) -> None:
    """Keeps only .l2.ldscore.gz and .l2.M_5_50; logs go into one gzip."""
    ld_dir = prep_dir / f"cts_{flavor}_ldscores"
    with gzip.open(prep_dir / f"cts_{flavor}_ldscore_logs.txt.gz", "wt") as out:
        for log in sorted(ld_dir.glob("*.log")):
            out.write(f"==> {log.name}\n{log.read_text()}\n")
    for pattern in ("*.log", "*.annot.gz", "*.l2.M"):
        for f in ld_dir.glob(pattern):
            f.unlink()


def write_cts(flavor: str, prep_dir: Path, chromosomes=CHROMOSOMES) -> Path:
    """Writes cts_<flavor>.txt once every item is complete, then drops files h2-cts does not read."""
    prep_dir = Path(prep_dir)
    cts, _ = flavor_inputs(flavor, prep_dir)
    control = ld_prefix(prep_dir, CONTROL, "Control")
    missing = [(s, k) for _, s in cts for k in chromosomes if not ld_complete(ld_prefix(prep_dir, flavor, s), k)]
    missing += [("Control", k) for k in chromosomes if not ld_complete(control, k)]
    if missing:
        raise RuntimeError(f"[{flavor}] {len(missing)} LD-score items missing, e.g. {missing[:5]}")
    _drop_unread_files(prep_dir, flavor)
    cts_txt = prep_dir / f"cts_{flavor}.txt"
    # first prefix's coefficient is reported
    cts_txt.write_text("".join(f"{s}\t{ld_prefix(prep_dir, flavor, s)},{control}\n" for _, s in cts))
    logger.info(f"[{flavor}] {cts_txt}: {len(cts)} cell types x {len(chromosomes)} chromosomes")
    return cts_txt


def finish_control(prep_dir: Path, chromosomes=CHROMOSOMES) -> Path:
    """Checks the control LD scores, drops unread files and records their prefix."""
    prep_dir = Path(prep_dir)
    control = ld_prefix(prep_dir, CONTROL, "Control")
    missing = [k for k in chromosomes if not ld_complete(control, k)]
    if missing:
        raise RuntimeError(f"[{CONTROL}] LD scores missing for chromosomes {missing}")
    _drop_unread_files(prep_dir, CONTROL)
    out = prep_dir / f"{CONTROL}_ldscores.txt"
    out.write_text(f"Control\t{control}\n")
    return out


def run_heritability_regression(
    cts_txt: str,
    sumstats_file: str,
    out_prefix: str,
    ref_ld_chr: str,
    w_ld_chr: str,
    runner,
    max_workers: int = 8,
) -> pd.DataFrame:
    """Runs --h2-cts per cell type concurrently (ldsc.py's own mode is serial) and merges the results."""
    cts_df = pd.read_csv(cts_txt, sep="\t", header=None, names=["cell_type", "prefix"])
    tmp_dir = Path(f"{out_prefix}_percell")
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir(parents=True)

    def _run_one(ct: str, prefix: str) -> pd.DataFrame:
        percell_out = str(tmp_dir / _re.sub(r"[^A-Za-z0-9_.-]", "_", str(ct)))
        percell_res = f"{percell_out}.cell_type_results.txt"
        percell_cts = f"{percell_out}.cts"
        with open(percell_cts, "w") as f:
            f.write(f"{ct}\t{prefix}\n")
        for attempt in range(3):
            if os.path.isfile(percell_res):
                break
            try:
                estimate_celltype_specific_heritability(
                    sumstats_file=sumstats_file, ref_ld_chr=ref_ld_chr, w_ld_chr=w_ld_chr,
                    ref_ld_chr_cts=percell_cts, out_prefix=percell_out, print_all_cts=False,
                    run=True, runner=runner,
                )
            except Exception as exc:
                logger.warning(f"S-LDSC regression for {ct}: attempt {attempt + 1}/3 failed: {exc}")
                time.sleep(10 * (attempt + 1))
        if not os.path.isfile(percell_res):
            raise RuntimeError(f"S-LDSC regression produced no results for {ct}: {percell_res}")
        return pd.read_csv(percell_res, sep="\t")

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(_run_one, row.cell_type, row.prefix) for row in cts_df.itertuples()]
        rows = [fut.result() for fut in futs]

    combined = pd.concat(rows, ignore_index=True)
    order = {ct: i for i, ct in enumerate(cts_df["cell_type"])}
    combined = combined.sort_values("Name", key=lambda s: s.map(order)).reset_index(drop=True)
    with gzip.open(f"{out_prefix}.log.gz", "wt") as out:
        for log in sorted(tmp_dir.glob("*.log")):
            out.write(f"==> {log.name}\n{log.read_text()}\n")
    shutil.rmtree(tmp_dir)
    return combined
