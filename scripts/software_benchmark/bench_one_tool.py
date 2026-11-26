import sys
import time

import numpy as np

TOOL = sys.argv[1]
PATTERN = sys.argv[2]
DATA_ROOT = sys.argv[3]

N_DONORS = 4783
N_VARIANTS = 134987
N_SCATTERED = 50

rng = np.random.default_rng(0)
idx_variants_scattered = sorted(rng.choice(N_VARIANTS, N_SCATTERED, replace=False).tolist())
idx_donors_scattered = sorted(rng.choice(N_DONORS, N_SCATTERED, replace=False).tolist())


def timeit(fn):
    t0 = time.perf_counter()
    fn()
    return (time.perf_counter() - t0) * 1000


if TOOL == "cellink":
    import anndata as ad
    import cellink.io as cio
    from hidata import HiData

    path = f"{DATA_ROOT}/cellink_chr21.zarr"
    adata = cio.read_pgen_zarr(path, backend="zarr")
    C = ad.AnnData(X=np.zeros((adata.shape[0], 1)))
    C.obs["donor_id"] = adata.obs_names.values
    C.obs["celltype"] = "x"
    adata.obs["donor_id"] = adata.obs_names.values
    hd = HiData(G=adata, C=C, group_id="donor_id")

    def densify(x):
        import dask.array as da
        return x.compute() if isinstance(x, da.Array) else np.asarray(x)

    if PATTERN == "row":
        fn = lambda: densify(hd.sel(G_obs=[0]).G.X)
    elif PATTERN == "col":
        fn = lambda: densify(hd.sel(G_var=[0]).G.X)
    elif PATTERN == "sv":
        fn = lambda: densify(hd.sel(G_var=idx_variants_scattered).G.X)
    elif PATTERN == "sd":
        fn = lambda: densify(hd.sel(G_obs=idx_donors_scattered).G.X)

elif TOOL == "pgenlib":
    import pgenlib

    path = f"{DATA_ROOT}/real_chr21_subset_pgen.pgen"
    r = pgenlib.PgenReader(path.encode())
    n_var = r.get_variant_ct()
    n_samp = r.get_raw_sample_ct()

    if PATTERN == "row":
        def fn():
            r.change_sample_subset(np.array([0], dtype=np.uint32))
            out = np.empty((1, n_var), dtype=np.int32)
            r.read_range(0, n_var, out, sample_maj=1)
            r.change_sample_subset(None)
    elif PATTERN == "col":
        def fn():
            out = np.empty(n_samp, dtype=np.int32)
            r.read(0, out)
    elif PATTERN == "sv":
        def fn():
            idx = np.array(idx_variants_scattered, dtype=np.uint32)
            out = np.empty((N_SCATTERED, n_samp), dtype=np.int32)
            r.read_list(idx, out)
    elif PATTERN == "sd":
        def fn():
            idx = np.array(idx_donors_scattered, dtype=np.uint32)
            r.change_sample_subset(idx)
            out = np.empty((N_SCATTERED, n_var), dtype=np.int32)
            r.read_range(0, n_var, out, sample_maj=1)
            r.change_sample_subset(None)

elif TOOL == "bed_reader":
    import bed_reader

    b = bed_reader.open_bed(f"{DATA_ROOT}/real_chr21_subset.bed")
    if PATTERN == "row":
        fn = lambda: b.read(index=(0, slice(None)))
    elif PATTERN == "col":
        fn = lambda: b.read(index=(slice(None), 0))
    elif PATTERN == "sv":
        fn = lambda: b.read(index=(slice(None), idx_variants_scattered))
    elif PATTERN == "sd":
        fn = lambda: b.read(index=(idx_donors_scattered, slice(None)))

elif TOOL == "pandas_plink":
    from pandas_plink import read_plink1_bin

    base = f"{DATA_ROOT}/real_chr21_subset"
    G = read_plink1_bin(f"{base}.bed", f"{base}.bim", f"{base}.fam", verbose=False)
    if PATTERN == "row":
        fn = lambda: G[0, :].values
    elif PATTERN == "col":
        fn = lambda: G[:, 0].values
    elif PATTERN == "sv":
        fn = lambda: G[:, idx_variants_scattered].values
    elif PATTERN == "sd":
        fn = lambda: G[idx_donors_scattered, :].values

elif TOOL == "cyvcf2":
    from cyvcf2 import VCF

    vcf_path = f"{DATA_ROOT}/real_chr21_subset_vcf.vcf.gz"
    if PATTERN == "row":
        fn = lambda: np.array([rec.gt_types[0] for rec in VCF(vcf_path)])
    elif PATTERN == "col":
        def fn():
            v = VCF(vcf_path)
            for rec in v("21"):
                return np.asarray(rec.gt_types)
    elif PATTERN == "sv":
        pvar = [l.split("\t")[1:3] for l in open(f"{DATA_ROOT}/real_chr21_subset_pgen.pvar") if not l.startswith("#")]
        targets = [(int(pvar[i][0]), pvar[i][1]) for i in idx_variants_scattered]

        def fn():
            v = VCF(vcf_path)
            out = []
            for p, vid in targets:
                for rec in v(f"21:{p}-{p}"):
                    if rec.ID == vid:
                        out.append(rec.gt_types)
                        break
            assert len(out) == N_SCATTERED
            return out
    elif PATTERN == "sd":
        def fn():
            return np.array([np.asarray(rec.gt_types)[idx_donors_scattered] for rec in VCF(vcf_path)])

elif TOOL == "bgen_reader":
    from bgen_reader import open_bgen

    bgen = open_bgen(f"{DATA_ROOT}/real_chr21_subset_bgen.bgen", verbose=False)
    if PATTERN == "row":
        fn = lambda: bgen.read(([0], slice(None)))
    elif PATTERN == "col":
        fn = lambda: bgen.read((slice(None), [0]))
    elif PATTERN == "sv":
        fn = lambda: bgen.read((slice(None), idx_variants_scattered))
    elif PATTERN == "sd":
        fn = lambda: bgen.read((idx_donors_scattered, slice(None)))

elif TOOL in ("sgkit_vcf2zarr", "sgkit_donor_major"):
    import zarr

    g = zarr.open_group(f"{DATA_ROOT}/{TOOL}.zarr", mode="r")
    gt = g["call_genotype"]  # (variant, sample, ploidy)

    def n_alt(x):
        return np.asarray(x).sum(axis=-1)

    if PATTERN == "row":
        fn = lambda: n_alt(gt[:, 0, :])
    elif PATTERN == "col":
        fn = lambda: n_alt(gt[0, :, :])
    elif PATTERN == "sv":
        fn = lambda: n_alt(gt[idx_variants_scattered, :, :])
    elif PATTERN == "sd":
        fn = lambda: n_alt(gt[:, idx_donors_scattered, :])

else:
    raise ValueError(f"unknown tool {TOOL!r}")

t_ms = timeit(fn)
print(f"RESULT,{TOOL},{PATTERN},{t_ms:.3f}")
