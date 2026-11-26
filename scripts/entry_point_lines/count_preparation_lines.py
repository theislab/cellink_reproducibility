#!/usr/bin/env python
from __future__ import annotations

import argparse
import csv
import importlib.metadata
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
BASE = REPO.parent
SCOOBY_ROOT = BASE / "scooby_finetune_pilot" / "ukb_train_fullcohort5088"
ONEK1K_HOME = REPO / "data" / "external" / "onek1k_cellink_data"

PACKAGES = {"cellink": "cellink-tools", "hidata": "hidata"}
CACHES = [Path(p) for p in [os.environ.get("CELLINK_DATA")] if p] + [BASE / "hca_gwas_inputs/cellink_data",
                                                                   Path.home() / "cellink_data"]
PYTHON = {"cellink": sys.executable,
          "scooby": "/nfs/users/nfs_l/la17/cardinal_analysis/analysis/la17/envs/scooby_train/bin/python",
          "scpoli": "/nfs/users/nfs_l/la17/miniforge3/envs/scpoli_embedding/bin/python"}

NETWORK_ROWS = {8, 16, 17, 22, 25}

CALLS = [
    (1, 1, "cellink._core.HiData.sel", "", "cellink"),
    (1, 2, "cellink.tl.external.run_tensorqtl", "cis", "cellink"),
    (1, 3, "cellink.tl.external.run_tensorqtl", "cis_independent", "cellink"),
    (1, 4, "cellink.tl.external.run_tensorqtl", "cis_nominal", "cellink"),
    (1, 5, "cellink.tl.external.run_tensorqtl", "cis_susie", "cellink"),
    (1, 6, "cellink.tl.external.run_tensorqtl", "trans", "cellink"),
    (1, 7, "cellink.resources.get_onek1k", "", "cellink"),
    (1, 8, "cellink.resources.get_gwas_catalog_study_summary_stats", "", "cellink"),
    (1, 9, "cellink.tl.coloc_abf", "", "cellink"),
    (1, 10, "cellink.tl.external.resolve_snp_and_exon_bins", "", "scooby"),
    (1, 11, "cellink.tl.external.configure_scooby_runner", "", "scooby"),
    (1, 12, "cellink.tl.external.convert_scooby_lora_checkpoint", "", "scooby"),
    (1, 13, "cellink.tl.external.build_scooby_embedding_scpoli", "", "scpoli"),
    (1, 14, "cellink.tl.external.train_scooby", "", "scooby"),
    (2, 15, "cellink.resources.get_1000genomes_plink_files", "", "cellink"),
    (2, 16, "cellink.tl.external.download_magma_references", "", "cellink"),
    (2, 17, "cellink.tl.external.get_magma_gene_loc", "", "cellink"),
    (2, 18, "cellink.tl.external.run_magma_pipeline", "external", "cellink"),
    (2, 19, "cellink.tl.external.run_magma_pipeline", "reference_panel", "cellink"),
    (2, 20, "cellink.tl.external.run_scdrs", "", "cellink"),
    (2, 21, "cellink.tl.external.run_seismic_torch", "", "cellink"),
    (2, 22, "cellink.tl.external.preprocess_for_sldsc", "", "cellink"),
    (2, 23, "cellink.tl.external.compute_celltype_programs", "", "cellink"),
    (2, 24, "cellink.tl.external.generate_sldsc_genesets", "", "cellink"),
    (2, 25, "cellink.tl.external.generate_gene_coord_file", "", "cellink"),
    (2, 26, "cellink.tl.external.configure_ldsc_runner", 'execution_mode="singularity"', "cellink"),
    (2, 27, "cellink.tl.external.make_annot_from_bimfile", "binary", "cellink"),
    (2, 28, "cellink.tl.external.make_annot_from_bimfile", "continuous", "cellink"),
    (2, 29, "cellink.tl.external.compute_ld_scores_with_annotations_from_bimfile", "", "cellink"),
    (2, 30, "cellink.resources.get_1000genomes_ld_scores", "", "cellink"),
    (2, 31, "cellink.resources.get_1000genomes_ld_weights", "", "cellink"),
    (2, 32, "cellink.tl.external.munge_sumstats", "", "cellink"),
    (2, 33, "cellink.tl.external.estimate_celltype_specific_heritability", "", "cellink"),
    (2, 34, "cellink.at.compute_acat", "", "cellink"),
]


class ToolReached(Exception):
    pass


def _raise(name):
    def stub(*a, **k):
        raise ToolReached(name)
    return stub


def _preimport():
    import importlib
    import pkgutil

    import cellink
    import hidata

    for pkg in (cellink, hidata):
        for m in pkgutil.walk_packages(pkg.__path__, f"{pkg.__name__}."):
            try:
                importlib.import_module(m.name)
            except Exception:
                pass


def _probe_ok(stub):
    def run(*a, **k):
        cmd = a[0] if a else k.get("args")
        if isinstance(cmd, list | tuple) and list(cmd[:2]) == [sys.executable, "-c"]:
            return subprocess.CompletedProcess(cmd, 0, "", "")
        return stub(*a, **k)
    return run


def _cached_retrieve(url, filename=None, *a, **k):
    if filename and Path(filename).exists():
        return str(filename), None
    raise ToolReached(f"download {url}")


def _stub_io(allow_net=False):
    import ftplib
    import shutil
    import urllib.request

    import requests

    names = {}
    targets = [(subprocess, "run"), (subprocess, "Popen"), (subprocess, "call"), (subprocess, "check_call"),
               (subprocess, "check_output"), (os, "system"), (urllib.request, "urlretrieve")]
    if not allow_net:
        targets += [(urllib.request, "urlopen"), (requests, "get"), (requests, "post"), (requests, "head"), (ftplib, "FTP")]
        requests.Session.request = _raise("requests.Session.request")
    for mod, attr in targets:
        orig = getattr(mod, attr)
        stub = _cached_retrieve if attr == "urlretrieve" else _raise(f"{mod.__name__}.{attr}")
        if (mod, attr) == (subprocess, "run"):
            stub = _probe_ok(stub)
        setattr(mod, attr, stub)
        names[id(orig)] = stub
    shutil.which = lambda *a, **k: "/usr/bin/true"
    for name, module in list(sys.modules.items()):
        if name.startswith(("cellink", "hidata")) and module is not None:
            for attr, val in list(vars(module).items()):
                if id(val) in names:
                    setattr(module, attr, names[id(val)])


def _genes(n):
    import pandas as pd

    gc = None
    for c in CACHES:
        f = c / "gene_coord_hgnc_GRCh37.txt"
        if f.exists():
            gc = pd.read_csv(f, sep=r"\s+")
            break
    gc = gc[gc["CHR"].astype(str).isin([str(i) for i in range(1, 23)])].drop_duplicates("GENE")
    return gc.iloc[:: max(1, len(gc) // n)].head(n)


def _toy_parts():
    import anndata as ad
    import numpy as np
    import pandas as pd
    rng = np.random.default_rng(0)
    nd, nv, ng = 40, 300, 12
    donors = [f"D{i}" for i in range(nd)]
    pos = np.sort(rng.choice(np.arange(1_000_000, 3_000_000), nv, replace=False))
    var = pd.DataFrame({"chrom": "1", "pos": pos, "a0": "A", "a1": "G"}, index=[f"1:{p}:A:G" for p in pos])
    G = ad.AnnData(X=rng.integers(0, 3, (nd, nv)).astype(np.float32),
                   obs=pd.DataFrame({"donor_id": donors, "sex": rng.choice(["M", "F"], nd)}, index=donors), var=var)
    G.obsm["gPCs"] = rng.normal(size=(nd, 20)).astype(np.float32)
    starts = np.linspace(1_200_000, 2_800_000, ng).astype(int)
    cvar = pd.DataFrame({"chrom": "1", "start": starts, "end": starts + 5_000}, index=[f"ENSG{i:011d}" for i in range(ng)])
    obs = pd.DataFrame({"donor_id": donors, "celltype": "T_CD8_EM", "n_cells": 20}, index=[f"c{i}" for i in range(nd)])
    C = ad.AnnData(X=rng.normal(size=(nd, ng)).astype(np.float32), obs=obs, var=cvar)
    return G, C


def _toy_hd():
    from hidata import HiData

    G, C = _toy_parts()
    return HiData(G=G, C=C, group_id="donor_id")


def _toy_atlas(n_genes=400, n_cells=300):
    import anndata as ad
    import numpy as np
    import pandas as pd

    rng = np.random.default_rng(0)
    g = _genes(n_genes)
    obs = pd.DataFrame({"cell_type": np.repeat(["ct_a", "ct_b", "ct_c"], n_cells // 3), "n_genes": rng.integers(500, 3000, n_cells),
                        "condition": "healthy"}, index=[f"cell{i}" for i in range(n_cells)])
    var = pd.DataFrame({"gene": g["GENE"].values}, index=g["GENE"].values)
    a = ad.AnnData(X=rng.poisson(1.0, (n_cells, len(g))).astype(np.float32), obs=obs, var=var)
    return a, g


def _bim(chrom=22):
    for c in CACHES:
        d = c / "1000genomes_plink_EUR"
        if (d / f"1000G.EUR.QC.{chrom}.bim").exists():
            return d, "1000G.EUR.QC."
    raise FileNotFoundError("1000G plink cache")


def _toy_gwas(n=3000):
    import numpy as np
    import pandas as pd

    d, p = _bim()
    bim = pd.read_csv(d / f"{p}22.bim", sep="\t", header=None, names=["CHR", "SNP", "CM", "BP", "A1", "A2"]).head(n)
    rng = np.random.default_rng(0)
    return pd.DataFrame({"chromosome": bim["CHR"].astype(str), "base_pair_location": bim["BP"], "variant_id": bim["SNP"],
                         "rsid": bim["SNP"], "effect_allele": bim["A1"], "other_allele": bim["A2"],
                         "beta": rng.normal(0, 0.02, n), "standard_error": 0.01, "p_value": rng.uniform(1e-8, 1, n),
                         "effect_allele_frequency": rng.uniform(0.05, 0.95, n), "n": 50_000})


def setup(row, work):
    import numpy as np
    import pandas as pd

    import cellink

    w = Path(work)
    if row in (2, 3):
        import tensorqtl.cis
        from cellink.tl.external import run_tensorqtl

        hd = _toy_hd()
        kw = dict(n_pcs=2, window=1_000_000, encode_sex=True, encode_age=False, additional_covariates=["gPCs"],
                  use_python_api=True)
        if row == 2:
            tensorqtl.cis.map_cis = _raise("tensorqtl.cis.map_cis")
            return {}, lambda: run_tensorqtl(hd, mode="cis", **kw)
        tensorqtl.cis.map_independent = _raise("tensorqtl.cis.map_independent")
        cis = pd.DataFrame({"qval": [0.001]}, index=pd.Index([hd.C.var_names[3]], name="phenotype_id"))
        return {}, lambda: run_tensorqtl(hd, mode="cis_independent", cis_output=cis, **kw)
    if row == 7:
        from cellink.resources import get_onek1k

        return {}, lambda: get_onek1k(data_home=os.environ.get("ONEK1K_HOME", str(ONEK1K_HOME)))
    if row == 1:
        hd = _toy_hd()
        mask = (hd.G.var["pos"] < 2_000_000).to_numpy()
        return {}, lambda: hd.sel(G_var=mask, C_obs=(hd.C.obs["celltype"] == "T_CD8_EM").to_numpy())
    if row in (4, 5, 6):
        import tensorqtl.cis
        import tensorqtl.susie
        import tensorqtl.trans
        from cellink.tl.external import run_tensorqtl

        hd = _toy_hd()
        kw = dict(n_pcs=2, window=1_000_000, prefix=str(w / "tq"), encode_sex=True, encode_age=False,
                  additional_covariates=["gPCs"], use_python_api=True)
        if row == 4:
            tensorqtl.cis.map_nominal = _raise("tensorqtl.cis.map_nominal")
            return {}, lambda: run_tensorqtl(hd, mode="cis_nominal", **kw)
        if row == 6:
            tensorqtl.trans.map_trans = _raise("tensorqtl.trans.map_trans")
            return {}, lambda: run_tensorqtl(hd, mode="trans", pval_threshold=1e-5, maf_threshold=0.05, batch_size=20000, **kw)
        tensorqtl.susie.susie = _raise("tensorqtl.susie.susie")
        gene = hd.C.var_names[3]
        cis = pd.DataFrame({"phenotype_id": [gene], "qval": [0.001]})
        prior = pd.Series(np.full(hd.G.n_vars, 1.0 / hd.G.n_vars), index=hd.G.var_names)
        kw.pop("prefix")
        return {"config": "cis_susie, prior_weights"}, lambda: run_tensorqtl(
            hd, mode="cis_susie", cis_output=cis, max_effects=10, prior_weights={gene: prior}, **kw)
    if row == 8:
        from cellink.resources import get_gwas_catalog_study_summary_stats

        return {}, lambda: get_gwas_catalog_study_summary_stats("GCST004132", genome_build="GRCh38")
    if row == 9:
        from cellink.tl import coloc_abf

        rng = np.random.default_rng(0)
        b1, b2 = rng.normal(0, 0.1, 500), rng.normal(0, 0.1, 500)
        return {}, lambda: coloc_abf(b1, np.full(500, 0.05), b2, np.full(500, 0.04))
    if row == 10:
        from cellink.tl.external import resolve_snp_and_exon_bins

        rng = np.random.default_rng(0)
        ctx = 524_288
        seq = "".join(rng.choice(list("ACGT"), ctx))
        off = ctx // 2
        a0 = seq[off - 1]
        start = 168_544_200 - off
        return {}, lambda: resolve_snp_and_exon_bins(
            chrom="chr1", pos=168_544_200, a0=a0, a1="G" if a0 != "G" else "A", window=seq, snp_offset=off,
            window_start=start, exon_intervals=[(168_540_000, 168_541_000), (168_546_000, 168_547_000)],
            bin_size=32, profile_offset_bp=163_840, num_bins=6144, context_window=ctx, variant_id="1:168544200:A:G")
    if row == 11:
        from cellink.tl.external import configure_scooby_runner

        return {}, lambda: configure_scooby_runner(device="cpu")
    if row == 12:
        import scooby.modeling
        from cellink.tl.external import configure_scooby_runner, convert_scooby_lora_checkpoint

        scooby.modeling.Scooby.from_pretrained = _raise("Scooby.from_pretrained")
        runner = configure_scooby_runner(device="cpu")
        ckpt = sorted((SCOOBY_ROOT / "checkpoints").glob("scooby_epoch_*_ukb_fullcohort5088_allfixes"))[0]
        return {}, lambda: convert_scooby_lora_checkpoint(str(ckpt), str(w / "converted"), cell_emb_dim=16, n_tracks=2,
                                                          use_transform_borzoi_emb=False, runner=runner)
    if row == 13:
        import anndata as ad

        ad.read = ad.read_h5ad
        import scarches.models.scpoli as sp
        from cellink.tl.external import build_scooby_embedding_scpoli

        sp.scPoli = _raise("scarches.scPoli")
        rng = np.random.default_rng(0)
        g = _genes(600)
        obs = pd.DataFrame({"pool_id": rng.choice(["p1", "p2", "p3"], 500), "celltype_2": rng.choice(["a", "b", "c"], 500)},
                           index=[f"c{i}" for i in range(500)])
        import scipy.sparse as sps

        adata = ad.AnnData(X=sps.csr_matrix(rng.poisson(1.0, (500, len(g))).astype(np.float32)), obs=obs,
                           var=pd.DataFrame(index=g["GENE"].values))
        return {}, lambda: build_scooby_embedding_scpoli(adata, condition_key="pool_id", cell_type_key="celltype_2",
                                                         latent_dim=16, checkpoint_dir=str(w / "scpoli"))
    if row == 14:
        import scooby.modeling
        import yaml
        from cellink.tl.external import UCSC_TO_ENSEMBL_CHR_MAP, configure_scooby_runner, train_scooby

        scooby.modeling.Scooby.from_pretrained = _raise("Scooby.from_pretrained")
        cfg = yaml.safe_load(open(REPO / "scripts/scooby_finetune/config_rna_only_ukb_fullcohort5088_allfixes.yaml"))
        d, m, t = cfg["data"], cfg["model"], cfg["training"]
        runner = configure_scooby_runner(device="cpu")
        return {}, lambda: train_scooby(
            rna_plus_path=d["rna_plus_path"], rna_minus_path=d["rna_minus_path"], embedding_path=d["embedding_path"],
            neighbors_path=d.get("neighbors_path"), output_dir=str(w / "train"), run_name="trace",
            sequences_path=d["sequences_path"], genome_path=d["genome_path"], chr_bed_to_fasta_map=UCSC_TO_ENSEMBL_CHR_MAP,
            pretrained_model=m["pretrained_model"], cell_emb_dim=m["cell_emb_dim"], num_tracks=m["num_tracks"],
            context_length=d["context_length"], batch_size=t["batch_size"], lr=float(t["lr"]), wd=float(t["wd"]),
            clip_global_norm=t["clip_global_norm"], warmup_steps=t["warmup_steps"], num_epochs=t["num_epochs"],
            eval_every_n=t["eval_every_n"], total_weight=t["total_weight"], test_fold=d["test_fold"], val_fold=d["val_fold"],
            shift_augs=tuple(d["shift_augs"]), rc_aug=d["rc_aug"], runner=runner,
            use_transform_borzoi_emb=t["use_transform_borzoi_emb"], mixed_precision=t["mixed_precision"],
            gradient_accumulation_steps=t["gradient_accumulation_steps"])
    from cellink.resources._utils import get_data_home

    resources = Path(cellink.__file__).parent / "resources" / "config"
    if row == 15:
        from cellink.resources import get_1000genomes_plink_files

        return {}, lambda: get_1000genomes_plink_files(config_path=resources / "1000genomes.yaml", population="EUR")
    if row == 16:
        from cellink.tl.external._magma import download_magma_references

        return {}, lambda: download_magma_references(genome_build="GRCh37", reference_panel="EUR",
                                                     config_file=resources / "magma.yaml")
    if row == 17:
        from cellink.tl.external import get_magma_gene_loc

        return {}, lambda: get_magma_gene_loc(genome_build="GRCh37")
    if row in (18, 19):
        from cellink.tl.external import run_magma_pipeline

        gwas = _toy_gwas()
        if row == 18:
            gwas["SNP"] = gwas["chromosome"] + "_" + gwas["base_pair_location"].astype(str) + "_" + gwas["effect_allele"] + "_" + gwas["other_allele"]
        else:
            gwas["SNP"] = gwas["rsid"]
        gwas = gwas.drop(columns=["rsid", "variant_id"])
        kw = dict(output_prefix=str(w / "magma"), col_mapping={"chromosome": "CHR", "base_pair_location": "BP", "p_value": "P"},
                  n_samples=50_000, magma_bin="magma", genome_build="GRCh37", gene_id_type="gene_name",
                  config_file=str(resources / "magma.yaml"))
        if row == 19:
            return {}, lambda: run_magma_pipeline(gwas, ld_source="reference_panel", reference_panel="EUR", **kw)
        ref = get_data_home() / "magma_references" / "g1000_eur"
        return {}, lambda: run_magma_pipeline(gwas, ld_source="external", external_ld_prefix=str(ref), **kw)
    if row == 20:
        import scdrs
        from cellink.tl.external import run_scdrs

        for f in ["preprocess", "score_cell"]:
            setattr(scdrs, f, _raise(f"scdrs.{f}"))
        a, g = _toy_atlas()
        gs = {"trait": (list(g["GENE"].values[:100]), list(np.ones(100)))}
        return {}, lambda: run_scdrs(a, gene_sets=gs, group_analysis=["cell_type"], corr_analysis=["n_genes"],
                                     gene_analysis=False, n_ctrl=20, n_pcs=10, prefix=str(w / "scdrs"), save_results=True,
                                     encode_sex=False, encode_age=False, min_genes=10, min_cells=5)
    if row == 21:
        from cellink.tl.external import run_seismic_torch

        a, g = _toy_atlas()
        rng = np.random.default_rng(1)
        mg = pd.DataFrame({"GENE": g["GENE"].values, "CHR": g["CHR"].values, "START": g["START"].values, "STOP": g["END"].values,
                           "NSNPS": 50, "NPARAM": 10, "N": 50_000, "ZSTAT": rng.normal(size=len(g)), "P": rng.uniform(size=len(g))})
        f = w / "magma.genes.out"
        mg.to_csv(f, sep=" ", index=False)
        return {}, lambda: run_seismic_torch(a.copy(), magma_file=str(f), cell_type_col="cell_type",
                                             prefix=str(w / "seismic"), save_results=True)
    if row in (22, 23, 24):
        from cellink.tl.external import compute_celltype_programs, generate_sldsc_genesets, preprocess_for_sldsc

        a, g = _toy_atlas()
        if row == 22:
            return {}, lambda: preprocess_for_sldsc(a, celltype_col="cell_type", gene_col="gene", gene_identifier_mode="name",
                                                    genome_build="GRCh37", inplace=False)
        import scanpy as sc

        n = a.copy()
        sc.pp.normalize_total(n)
        sc.pp.log1p(n)
        if row == 23:
            return {}, lambda: compute_celltype_programs(n, celltype_col="cell_type", out_dir=str(w / "sclinker"),
                                                         prefix="sclinker", save=True)
        filt, _, spec = preprocess_for_sldsc(a, celltype_col="cell_type", gene_col="gene", gene_identifier_mode="name",
                                             genome_build="GRCh37", inplace=False)
        return {}, lambda: generate_sldsc_genesets(spec, filt, out_dir=str(w / "genesets"), top_frac=0.1, overwrite=False)
    if row == 25:
        from cellink.tl.external import generate_gene_coord_file

        return {}, lambda: generate_gene_coord_file(str(w / "gene_coords.txt"), gene_identifier_mode="name",
                                                    genome_build="GRCh37", overwrite=True)
    runner_cfg = {"execution_mode": "singularity", "singularity_image": str(w / "ldsc.sif"), "ldsc_command": "/ldsc/ldsc.py",
                  "make_annot_command": "/ldsc/make_annot.py", "munge_command": "/ldsc/munge_sumstats.py"}
    if row == 26:
        from cellink.tl.external import configure_ldsc_runner

        return {}, lambda: configure_ldsc_runner(config_dict=runner_cfg)
    if row in (27, 28, 29):
        from cellink.tl.external import compute_ld_scores_with_annotations_from_bimfile, configure_ldsc_runner, make_annot_from_bimfile

        runner = configure_ldsc_runner(config_dict=runner_cfg)
        d, p = _bim()
        a, g = _toy_atlas()
        gc_file = w / "gene_coords.txt"
        pd.DataFrame({"GENE": g["GENE"], "CHR": "chr" + g["CHR"].astype(str), "START": g["START"], "END": g["END"]}).to_csv(
            gc_file, sep="\t", index=False)
        if row == 27:
            gs = w / "ct_a.GeneSet"
            gs.write_text("\n".join(g["GENE"].values[:50]) + "\n")
            return {}, lambda: make_annot_from_bimfile(bimfile=str(d / f"{p}22.bim"), annot_file=str(w / "b.22.annot.gz"),
                                                       gene_set_file=str(gs), gene_coord_file=str(gc_file), windowsize=100_000,
                                                       runner=runner)
        if row == 28:
            sc_ = pd.Series(np.linspace(0, 1, len(g)), index=g["GENE"].values)
            return {}, lambda: make_annot_from_bimfile(bimfile=str(d / f"{p}22.bim"), annot_file=str(w / "c.22.annot.gz"),
                                                       scores=sc_, gene_coord_file=str(gc_file), windowsize=100_000,
                                                       score_agg="max")
        annot = w / "c.22.annot.gz"
        sc_ = pd.Series(np.linspace(0, 1, len(g)), index=g["GENE"].values)
        make_annot_from_bimfile(bimfile=str(d / f"{p}22.bim"), annot_file=str(annot), scores=sc_,
                                gene_coord_file=str(gc_file), windowsize=100_000, score_agg="max")
        return {}, lambda: compute_ld_scores_with_annotations_from_bimfile(
            bfile_prefix=str(d / f"{p}22"), annot_file=str(annot), out_prefix=str(w / "ld.22"), run=True, runner=runner)
    if row in (30, 31):
        from cellink.resources import get_1000genomes_ld_scores, get_1000genomes_ld_weights

        fn = get_1000genomes_ld_scores if row == 30 else get_1000genomes_ld_weights
        return {}, lambda: fn(config_path=resources / "1000genomes.yaml", population="EUR", return_path=True)
    if row in (32, 33):
        from cellink.tl.external import configure_ldsc_runner, estimate_celltype_specific_heritability, munge_sumstats

        runner = configure_ldsc_runner(config_dict=runner_cfg)
        if row == 32:
            gw = _toy_gwas().rename(columns={"rsid": "SNP", "effect_allele": "A1", "other_allele": "A2", "beta": "BETA",
                                             "p_value": "P", "n": "N"})[["SNP", "A1", "A2", "BETA", "P", "N"]]
            f = w / "gwas_std.tsv.gz"
            gw.to_csv(f, sep="\t", index=False)
            return {}, lambda: munge_sumstats(sumstats_file=str(f), out_prefix=str(w / "munged"), n_samples=50_000,
                                              signed_sumstats=("BETA", 0), runner=runner, run=True)
        ss = w / "munged.sumstats.gz"
        _toy_gwas().rename(columns={"rsid": "SNP", "effect_allele": "A1", "other_allele": "A2"}).assign(
            Z=0.1, N=50_000)[["SNP", "A1", "A2", "Z", "N"]].to_csv(ss, sep="\t", index=False)
        cts = w / "ct.ldcts"
        cts.write_text(f"ct_a\t{w}/ld_ct_a.,{w}/ld_ctrl.\n")
        ldsc_dir, ldsc_prefix = __import__("cellink.resources", fromlist=["x"]).get_1000genomes_ld_scores(
            config_path=resources / "1000genomes.yaml", population="EUR", return_path=True)
        wdir, wprefix = __import__("cellink.resources", fromlist=["x"]).get_1000genomes_ld_weights(
            config_path=resources / "1000genomes.yaml", population="EUR", return_path=True)
        return {}, lambda: estimate_celltype_specific_heritability(
            sumstats_file=str(ss), ref_ld_chr=os.path.join(ldsc_dir, ldsc_prefix), w_ld_chr=os.path.join(wdir, wprefix),
            ref_ld_chr_cts=str(cts), out_prefix=str(w / "h2cts"), run=True, runner=runner)
    if row == 34:
        from cellink.at import compute_acat

        pv = np.random.default_rng(0).uniform(1e-6, 1, (16, 5))
        return {}, lambda: compute_acat(pv)
    raise ValueError(row)


def trace(row, work, out):
    import coverage

    out = Path(out) if Path(out).is_absolute() else REPO / out

    import cellink
    import hidata

    _preimport()
    pkgs = [Path(m.__file__).resolve().parent for m in (cellink, hidata)]
    meta, fn = setup(row, work)
    _stub_io(allow_net=row in NETWORK_ROWS)
    cov = coverage.Coverage(data_file=None, source=[str(p) for p in pkgs], config_file=False)
    stopped, error = "returned", None
    cov.start()
    try:
        fn()
    except ToolReached as e:
        stopped = str(e)
    except Exception as e:
        stopped, error = "error", f"{type(e).__name__}: {e}"[:500]
    finally:
        cov.stop()
    lines = {}
    for f in cov.get_data().measured_files():
        _, stmts, _, missing, _ = cov.analysis2(f)
        hit = sorted(set(stmts) - set(missing))
        if hit:
            pkg = next(p for p in pkgs if Path(f).resolve().is_relative_to(p))
            lines[str(Path(f).resolve().relative_to(pkg.parent))] = hit
    json.dump({"row": row, "stopped_at": stopped, "error": error, "lines": lines, **meta}, open(out, "w"))


def overlay(dst):
    dst.mkdir(parents=True, exist_ok=True)
    for c in CACHES:
        if not c.exists():
            continue
        for p in c.iterdir():
            link = dst / p.name
            if p.is_dir():
                link.mkdir(exist_ok=True)
                for q in p.iterdir():
                    if not (link / q.name).exists():
                        (link / q.name).symlink_to(q)
            elif not link.exists():
                link.symlink_to(p)
    return dst


def copy_published(dst):
    for module, dist in PACKAGES.items():
        pkg = Path(importlib.util.find_spec(module).submodule_search_locations[0])
        info = pkg.parent / f"{dist.replace('-', '_')}-{importlib.metadata.version(dist)}.dist-info"
        shutil.copytree(pkg, dst / pkg.name, ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(info, dst / info.name)
    return dst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", type=int, nargs="*")
    ap.add_argument("--out-dir", default=str(REPO / "data" / "entry_point_lines"))
    ap.add_argument("--onek1k-home", default=str(ONEK1K_HOME))
    ap.add_argument("--trace", type=int)
    ap.add_argument("--work")
    ap.add_argument("--result")
    a = ap.parse_args()
    if a.trace:
        trace(a.trace, a.work, a.result)
        return 0
    versions = {k: importlib.metadata.version(v) for k, v in PACKAGES.items()}
    out = Path(a.out_dir).resolve()
    (out / "traces").mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="eplines_", dir=out))
    cache = overlay(work / "cellink_data")
    published = copy_published(work / "published")
    for app, row, func, config, env in CALLS:
        if a.rows and row not in a.rows:
            continue
        res = out / "traces" / f"row{row:02d}.json"
        wd = work / f"row{row:02d}"
        wd.mkdir()
        envv = dict(os.environ, CELLINK_DATA=str(cache), ONEK1K_HOME=a.onek1k_home, OMP_NUM_THREADS="2", MPLBACKEND="Agg")
        if env != "cellink":
            envv["PYTHONPATH"] = str(published)
        p = subprocess.run([PYTHON[env], str(HERE), "--trace", str(row), "--work", str(wd), "--result", str(res)],
                           env=envv, cwd=wd, capture_output=True, text=True)
        if p.returncode or not res.exists():
            r = {"row": row, "stopped_at": "crash", "error": p.stderr[-800:], "lines": {}}
            json.dump(r, open(res, "w"))
        r = json.load(open(res))
        print(f"row {row:2d} {func} [{config}] {sum(len(v) for v in r['lines'].values())} lines, {r['stopped_at']}", flush=True)
    shutil.rmtree(work)
    rows, union = [], set()
    for app, row, func, config, env in CALLS:
        res = out / "traces" / f"row{row:02d}.json"
        if not res.exists():
            return 0
        r = json.load(open(res))
        rows.append(dict(application=app, row=row, function=func, config=r.get("config", config),
                         preparation_lines=sum(len(v) for v in r["lines"].values()),
                         hidata_lines=sum(len(v) for k, v in r["lines"].items() if k.startswith("hidata/")),
                         stopped_at=r["stopped_at"], error=r["error"] or "", cellink_version=versions["cellink"],
                         hidata_version=versions["hidata"]))
        union |= {(fn, ln) for fn, lns in r["lines"].items() for ln in lns}
    with open(out / "preparation_lines.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    summary = {"calls": len(rows), "distinct_entry_points": len({r["function"] for r in rows}),
               "union_lines": len(union), "per_call_sum": sum(r["preparation_lines"] for r in rows)}
    json.dump(summary, open(out / "summary.json", "w"), indent=2)
    print(summary)
    failed = [r["row"] for r in rows if r["stopped_at"] in ("crash", "error")]
    if failed:
        print(f"rows failed: {failed}", file=sys.stderr)
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
