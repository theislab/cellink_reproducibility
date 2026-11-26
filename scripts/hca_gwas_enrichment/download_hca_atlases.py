#!/usr/bin/env python3
import argparse
import json
import sys
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests
from tqdm import tqdm

API_BASE = "https://api.cellxgene.cziscience.com"

HCA_ATLASES = [
    {
        "network": "Organoid",
        "name": "Human Endoderm-derived Organoid Cell Atlas (HEOCA) v1.0",
        "collection_id": "6282a908-f162-44a2-99a3-8a942e4271b2",
        "publication": "Xu, Halle et al. (2025) Nat Genet",
        "portal_url": "https://data.humancellatlas.org/hca-bio-networks/organoid/atlases/organoid-endoderm-v1-0",
    },
]


def _safe_name(s: str) -> str:
    """Replace any character that isn't alphanumeric, hyphen, or underscore with '_'."""
    return "".join(c if c.isalnum() or c in "-_" else "_" for c in s).strip("_")


def fetch_collection(session: requests.Session, collection_id: str) -> dict | None:
    url = f"{API_BASE}/curation/v1/collections/{collection_id}"
    try:
        r = session.get(url, timeout=60)
        r.raise_for_status()
        return r.json()
    except Exception as e:
        print(f"  [!] Could not fetch collection {collection_id}: {e}")
        return None


def resolve_h5ad_url(dataset: dict) -> str | None:
    for asset in dataset.get("assets", []):
        if asset.get("filetype") == "H5AD":
            return asset.get("url") or asset.get("s3_uri")
    return None


def download_file(url: str, dest: Path, session: requests.Session) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with session.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        total = int(r.headers.get("content-length", 0))
        with open(dest, "wb") as f, tqdm(
            desc=dest.name,
            total=total,
            unit="B",
            unit_scale=True,
            unit_divisor=1024,
            leave=False,
            ncols=100,
        ) as bar:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                f.write(chunk)
                bar.update(len(chunk))


def load_atlases(session: requests.Session) -> list[dict]:
    """Fetch API metadata for each atlas."""
    result = []
    for atlas in HCA_ATLASES:
        cid = atlas["collection_id"]
        print(f"  → Fetching: {atlas['name']}")
        detail = fetch_collection(session, cid)
        if detail:
            result.append({**atlas, "datasets": detail.get("datasets", [])})
        else:
            print(f"    [!] Skipped (API error).")
    return result


def print_summary(atlases: list[dict]) -> None:
    total = sum(len(a["datasets"]) for a in atlases)
    print("\n" + "=" * 70)
    print(f"  {len(atlases)} atlas(es)  |  {total} dataset(s) total")
    print("=" * 70)
    for a in atlases:
        print(f"\n  [{a['network']}]  {a['name']}")
        print(f"    {a['publication']}")
        print(f"    {a['portal_url']}")
        print(f"    {len(a['datasets'])} dataset(s):")
        for ds in a["datasets"]:
            name = ds.get("title") or ds.get("name") or ds.get("dataset_id", "?")
            cells = ds.get("cell_count", "?")
            url = resolve_h5ad_url(ds) or "NO URL"
            cell_str = f"{cells:,}" if isinstance(cells, int) else str(cells)
            print(f"      • {name}  [{cell_str} cells]")
            print(f"        {url}")
    print()


def build_tasks(atlases: list[dict], output_dir: Path) -> list[tuple]:
    tasks = []
    for a in atlases:
        safe_network = _safe_name(a["network"])
        safe_atlas   = _safe_name(a["name"])
        safe_dir     = output_dir / safe_network / safe_atlas

        for ds in a["datasets"]:
            url = resolve_h5ad_url(ds)
            if not url:
                print(f"  [!] No h5ad URL for: {ds.get('dataset_id', '?')}, skipping.")
                continue
            name = ds.get("title") or ds.get("name") or ds.get("dataset_id", "dataset")
            safe_name = _safe_name(name)
            tasks.append((url, safe_dir / f"{safe_name}.h5ad", name))
    return tasks


def run_downloads(tasks: list[tuple], workers: int, dry_run: bool) -> None:
    if not tasks:
        print("[!] No downloadable files found.")
        return

    pending = [(url, dest, name) for url, dest, name in tasks if not dest.exists()]
    skipped = len(tasks) - len(pending)
    if skipped:
        print(f"  Skipping {skipped} file(s) already on disk.")

    if dry_run:
        print(f"\n  DRY RUN: {len(pending)} file(s) would be downloaded:\n")
        for url, dest, name in pending:
            print(f"    {dest}")
            print(f"      ← {url}\n")
        return

    if not pending:
        print("  Nothing new to download.")
        return

    print(f"\n[*] Downloading {len(pending)} file(s) using {workers} thread(s)...\n")
    session = requests.Session()
    lock = threading.Lock()
    done = 0

    def _dl(args):
        nonlocal done
        url, dest, name = args
        try:
            download_file(url, dest, session)
            with lock:
                done += 1
                print(f"  [{done}/{len(pending)}] ✓ {dest.name}")
        except Exception as e:
            print(f"  [!] FAILED {name}: {e}")

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for _ in as_completed([ex.submit(_dl, t) for t in pending]):
            pass

    print(f"\n[✓] Finished: {done}/{len(pending)} files saved.")


def main():
    p = argparse.ArgumentParser(
        description="Download the HCA atlas this pipeline uses (Organoid/HEOCA) from CELLxGENE.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--output-dir", "-o", default=str(Path(__file__).parent / "hca_atlases"),
                   help="Where to save .h5ad files (default: hca_atlases/ next to this script)")
    p.add_argument("--dry-run", "-n", action="store_true",
                   help="List files that would be downloaded, without downloading")
    p.add_argument("--workers", "-w", type=int, default=2,
                   help="Parallel download threads (default: 2)")
    p.add_argument("--list", action="store_true",
                   help="Print the HCA atlas metadata and exit")
    p.add_argument("--save-manifest", metavar="FILE",
                   help="Save a JSON manifest of all datasets to FILE")
    args = p.parse_args()

    if args.list:
        for a in HCA_ATLASES:
            print(f"  [{a['network']}]  {a['name']}")
            print(f"    Collection ID : {a['collection_id']}")
            print(f"    Publication   : {a['publication']}")
            print(f"    Portal        : {a['portal_url']}\n")
        return

    session = requests.Session()
    session.headers["User-Agent"] = "hca-atlas-downloader/2.0"

    print(f"\n[*] Loading HCA atlas metadata from CELLxGENE API...\n")
    atlases = load_atlases(session)

    if not atlases:
        print("[!] No atlases loaded.")
        sys.exit(1)

    print_summary(atlases)

    if args.save_manifest:
        manifest = [
            {
                "network": a["network"],
                "name": a["name"],
                "collection_id": a["collection_id"],
                "publication": a["publication"],
                "portal_url": a["portal_url"],
                "datasets": [
                    {
                        "dataset_id": ds.get("dataset_id"),
                        "title": ds.get("title") or ds.get("name"),
                        "cell_count": ds.get("cell_count"),
                        "h5ad_url": resolve_h5ad_url(ds),
                    }
                    for ds in a["datasets"]
                ],
            }
            for a in atlases
        ]
        Path(args.save_manifest).write_text(json.dumps(manifest, indent=2))
        print(f"[*] Manifest saved → {args.save_manifest}\n")

    tasks = build_tasks(atlases, Path(args.output_dir))
    run_downloads(tasks, args.workers, args.dry_run)


if __name__ == "__main__":
    main()