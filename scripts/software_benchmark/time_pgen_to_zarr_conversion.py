import shutil
import subprocess
import sys
import time
from pathlib import Path

import cellink.io as cio

DATA_ROOT = sys.argv[1]
OUT_CSV = sys.argv[2]
N_TRIALS = int(sys.argv[3]) if len(sys.argv) > 3 else 10

pgen_prefix = f"{DATA_ROOT}/real_chr21_subset_pgen.pgen"
scratch_out = Path(DATA_ROOT) / "_pgen_to_zarr_conversion_timing_scratch.zarr"

rows = ["tool,pattern,time_ms,trial"]
for trial in range(1, N_TRIALS + 1):
    if scratch_out.exists():
        shutil.rmtree(scratch_out)
    src = [str(Path(pgen_prefix).with_suffix(s).resolve()) for s in (".pgen", ".pvar", ".psam")]
    subprocess.run(["vmtouch", "-e", *src], check=True, stdout=subprocess.DEVNULL)
    t0 = time.perf_counter()
    cio.stream_pgen_to_zarr(
        pgen_prefix,
        str(scratch_out),
        chunk_samples=4783,
        chunk_variants=1024,
        return_adata=False,
    )
    t_ms = (time.perf_counter() - t0) * 1000
    rows.append(f"cellink,pgen_to_zarr_conversion,{t_ms:.3f},{trial}")
    print(f"RESULT,cellink,pgen_to_zarr_conversion,{t_ms:.3f}")

if scratch_out.exists():
    shutil.rmtree(scratch_out)

Path(OUT_CSV).write_text("\n".join(rows) + "\n")
print(f"Wrote {N_TRIALS} trials -> {OUT_CSV}")
