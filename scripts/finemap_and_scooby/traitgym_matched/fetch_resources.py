#!/usr/bin/env python
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RES = Path(__file__).resolve().parents[3] / "data" / "traitgym_resources"
PANUKB = "https://pan-ukb-us-east-1.s3.amazonaws.com"
LD_PREFIX = "ld_release/UKBB.EUR.ldscore.ht/"
CRE_URL = "https://downloads.wenglab.org/Registry-V3/GRCh38-cCREs.bed"
GTF_URL = "http://ftp.ensembl.org/pub/release-107/gtf/homo_sapiens/Homo_sapiens.GRCh38.107.chr.gtf.gz"
VEP_CACHE_URL = "https://ftp.ensembl.org/pub/release-109/variation/indexed_vep_cache/homo_sapiens_vep_109_GRCh38.tar.gz"
VEP_IMAGE = "docker://ensemblorg/ensembl-vep:release_109.1"
SINGULARITY = "/software/singularity/3.11.4/bin/singularity"


def download(url: str, dest: Path) -> None:
    if dest.exists():
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.parent / (dest.name + ".part")
    with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as fh:
        shutil.copyfileobj(r, fh, length=16 << 20)
    tmp.replace(dest)


def list_s3_keys(prefix: str) -> list[str]:
    keys, token = [], None
    while True:
        query = {"list-type": "2", "prefix": prefix, **({"continuation-token": token} if token else {})}
        xml = urllib.request.urlopen(f"{PANUKB}/?{urllib.parse.urlencode(query)}", timeout=120).read().decode()
        keys += [k for k in re.findall(r"<Key>([^<]+)</Key>", xml) if not k.endswith("/")]
        match = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", xml)
        if match is None:
            return keys
        token = match.group(1)


def fetch_ldscore() -> None:
    keys = list_s3_keys(LD_PREFIX)
    print(f"[fetch] Pan-UKB LD score table: {len(keys):,} files", flush=True)
    with ThreadPoolExecutor(16) as pool:
        list(pool.map(lambda k: download(f"{PANUKB}/{urllib.parse.quote(k)}", RES / k.removeprefix("ld_release/")), keys))


def fetch_vep() -> None:
    sif = RES / "ensembl-vep_release_109.1.sif"
    if not sif.exists():
        subprocess.run([SINGULARITY, "pull", str(sif), VEP_IMAGE], check=True)
    cache_dir = RES / "vep_cache"
    if not (cache_dir / "homo_sapiens" / "109_GRCh38").exists():
        tarball = RES / "homo_sapiens_vep_109_GRCh38.tar.gz"
        download(VEP_CACHE_URL, tarball)
        cache_dir.mkdir(parents=True, exist_ok=True)
        subprocess.run(["tar", "-xzf", str(tarball), "-C", str(cache_dir)], check=True)
        tarball.unlink()


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("what", choices=["ldscore", "vep", "annotation"])
    args = p.parse_args()
    if args.what == "ldscore":
        fetch_ldscore()
    elif args.what == "vep":
        fetch_vep()
    else:
        download(CRE_URL, RES / "GRCh38-cCREs.bed")
        download(GTF_URL, RES / "Homo_sapiens.GRCh38.107.chr.gtf.gz")
    print(f"[fetch] {args.what} done", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
