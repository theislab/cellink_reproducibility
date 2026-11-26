from __future__ import annotations

import argparse
import time
from pathlib import Path

import pandas as pd
import requests

DEFAULT_VARIANT_ID = "1:168543115:A:G"  # rs145612363, GRCh38, 1-based; cs3's flagship candidate

# (srx_id, gsm_id, gse_id, cell_type, antigen)
CD8_H3K4ME3_EXPERIMENTS = [
    ("SRX1142251", "GSM1847925", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142253", "GSM1847927", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142255", "GSM1847929", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142257", "GSM1847931", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142259", "GSM1847933", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142261", "GSM1847935", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142262", "GSM1847936", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142263", "GSM1847937", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142264", "GSM1847938", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142266", "GSM1847940", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142268", "GSM1847942", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142270", "GSM1847944", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142271", "GSM1847945", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142273", "GSM1847947", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142275", "GSM1847949", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142277", "GSM1847951", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142279", "GSM1847953", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142281", "GSM1847955", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142283", "GSM1847957", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142285", "GSM1847959", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142287", "GSM1847961", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142289", "GSM1847963", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142291", "GSM1847965", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142293", "GSM1847967", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142295", "GSM1847969", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142297", "GSM1847971", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142299", "GSM1847973", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142302", "GSM1847976", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142304", "GSM1847978", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142306", "GSM1847980", "GSE71952", "CD8 T cells", "H3K4me3"),
    ("SRX1142308", "GSM1847982", "GSE71952", "CD8 T cells", "H3K4me3"),
]


def fetch_peak(srx_id: str, variant_chrom: str, variant_pos: int, retries: int = 5) -> tuple[int | None, int | None]:
    """Returns (start, end) of the first bed05 peak on variant_chrom overlapping variant_pos, or (None, None) if no such peak exists."""
    url = f"https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/{srx_id}.05.bed"
    last_exc = None
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            for line in r.text.splitlines():
                fields = line.split("\t")
                if len(fields) < 3 or fields[0] != variant_chrom:
                    continue
                start, end = int(fields[1]), int(fields[2])
                if start < variant_pos <= end:
                    return start, end
            return None, None
        except requests.exceptions.RequestException as exc:
            last_exc = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"ChIP-Atlas unreachable for {srx_id} after {retries} attempts") from last_exc


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=str(Path(__file__).resolve().parents[3]))
    p.add_argument("--out-dir", default=None, help="default: <root>/results/finemap/_supplementary")
    p.add_argument("--variant-id", default=DEFAULT_VARIANT_ID,
                    help="target variant_id, e.g. 1:168543115:A:G (default: cs3's flagship candidate)")
    p.add_argument("--out-name", default="xcl2_cs3_h3k4me3_chipatlas_overlap.csv",
                    help="output filename under results/finemap/_supplementary/")
    args = p.parse_args()
    chrom, pos, _a0, _a1 = args.variant_id.split(":")
    variant_chrom = f"chr{chrom}" if not chrom.startswith("chr") else chrom
    variant_pos = int(pos)
    out_dir = Path(args.out_dir) if args.out_dir else Path(args.root) / "results" / "finemap" / "_supplementary"
    out_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for srx_id, gsm_id, gse_id, cell_type, antigen in CD8_H3K4ME3_EXPERIMENTS:
        start, end = fetch_peak(srx_id, variant_chrom, variant_pos)
        overlaps = start is not None
        rows.append({
            "srx_id": srx_id,
            "gsm_id": gsm_id,
            "gse_id": gse_id,
            "cell_type": cell_type,
            "antigen": antigen,
            "peak_start": start,
            "peak_end": end,
            "overlaps_variant": overlaps,
        })
        print(f"{srx_id} ({gsm_id}): {'overlap ' + str(start) + '-' + str(end) if overlaps else 'no peak'}")
        time.sleep(0.2)

    out = pd.DataFrame(rows)
    n_overlap = int(out["overlaps_variant"].sum())
    print(f"\n{n_overlap} of {len(out)} real CD8+ H3K4me3 ChIP-seq experiments (GSE71952) "
          f"call a peak overlapping {variant_chrom}:{variant_pos}")

    out_path = out_dir / args.out_name
    out.to_csv(out_path, index=False)
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
