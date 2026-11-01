#!/usr/bin/env python3
"""Inventory and download only Coates GSE287808 BCR supplementary files."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "source"
SOFT = SOURCE / "GSE287808_gsm.soft.txt"
MANIFEST = SOURCE / "bcr_file_manifest.tsv"
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287808&targ=gsm&form=text&view=full"


def fetch_metadata() -> str:
    SOURCE.mkdir(parents=True, exist_ok=True)
    if not SOFT.exists():
        request = urllib.request.Request(GEO, headers={"User-Agent": "HPI-Coates-BCR/1.0"})
        with urllib.request.urlopen(request, timeout=120) as response:
            SOFT.write_bytes(response.read())
    return SOFT.read_text()


def parse_samples(text: str) -> list[dict]:
    samples = []
    current = None
    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            if current:
                samples.append(current)
            current = {"geo_sample_id": line.split("=", 1)[1].strip(), "supplementary": []}
            continue
        if current is None or not line.startswith("!Sample_"):
            continue
        key, value = line[1:].split("=", 1)
        key, value = key.strip(), value.strip()
        if key in {"Sample_title", "Sample_source_name_ch1"}:
            current[key] = value
        elif key == "Sample_description":
            current.setdefault(key, []).append(value)
        elif key.startswith("Sample_supplementary_file"):
            current["supplementary"].append(value.replace("ftp://", "https://", 1))
    if current:
        samples.append(current)
    return samples


def inventory() -> list[dict[str, str]]:
    items = []
    for sample in parse_samples(fetch_metadata()):
        descriptions = sample.get("Sample_description", [])
        is_bcr = "BCR" in descriptions or "BRC-seq" in sample.get("Sample_title", "")
        if not is_bcr:
            continue
        # Some control BCR filenames do not contain the letters "BCR".
        # Select the library by its GEO description, then include both files.
        bcr_urls = sample["supplementary"]
        gsm = sample["geo_sample_id"]
        for url in bcr_urls:
            name = Path(url).name
            items.append(
                {
                    "study_id": "GSE287808",
                    "geo_sample_id": gsm,
                    "sample_title": sample.get("Sample_title", ""),
                    "tissue": sample.get("Sample_source_name_ch1", ""),
                    "filename": name,
                    "source_url": url,
                    "relative_path": f"files/{name}",
                }
            )
    return sorted(items, key=lambda row: (row["geo_sample_id"], row["filename"]))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def valid_gzip(path: Path) -> bool:
    try:
        with gzip.open(path, "rb") as handle:
            for _ in iter(lambda: handle.read(1024 * 1024), b""):
                pass
        return True
    except (OSError, EOFError):
        return False


def download(item: dict[str, str]) -> dict[str, str | int]:
    target = SOURCE / item["relative_path"]
    target.parent.mkdir(parents=True, exist_ok=True)
    status = "present"
    if not target.exists() or not valid_gzip(target):
        status = "downloaded"
        part = target.with_suffix(target.suffix + ".part")
        for attempt in range(4):
            try:
                request = urllib.request.Request(item["source_url"], headers={"User-Agent": "HPI-Coates-BCR/1.0"})
                with urllib.request.urlopen(request, timeout=120) as response, part.open("wb") as handle:
                    for chunk in iter(lambda: response.read(1024 * 1024), b""):
                        handle.write(chunk)
                if not valid_gzip(part):
                    raise ValueError("Gzip integrity check failed")
                os.replace(part, target)
                break
            except Exception:
                part.unlink(missing_ok=True)
                if attempt == 3:
                    raise
                time.sleep(5 * (attempt + 1))
    return {**item, "status": status, "bytes": target.stat().st_size, "sha256": sha256(target), "gzip_integrity": "pass"}


def write_manifest(rows: list[dict]) -> None:
    fields = ["study_id", "geo_sample_id", "sample_title", "tissue", "filename", "source_url", "relative_path", "status", "bytes", "sha256", "gzip_integrity"]
    with MANIFEST.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inventory-only", action="store_true")
    args = parser.parse_args()
    items = inventory()
    samples = sorted({row["geo_sample_id"] for row in items})
    print(f"BCR samples: {len(samples)}")
    print(f"BCR files: {len(items)}")
    for gsm in samples:
        rows = [row for row in items if row["geo_sample_id"] == gsm]
        print(f"{gsm}\t{rows[0]['tissue']}\t{rows[0]['sample_title']}\t{len(rows)} files")
    if args.inventory_only:
        return
    results = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = [pool.submit(download, item) for item in items]
        for index, future in enumerate(as_completed(futures), start=1):
            result = future.result()
            results.append(result)
            print(f"[{index}/{len(items)}] {result['status']}: {result['filename']}", flush=True)
    results.sort(key=lambda row: (row["geo_sample_id"], row["filename"]))
    write_manifest(results)
    print(f"Manifest: {MANIFEST}")
    print(f"Total MiB: {sum(int(row['bytes']) for row in results) / 1024**2:.2f}")


if __name__ == "__main__":
    main()
