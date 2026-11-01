"""Download only public processed BCR files explicitly listed by GEO."""
from pathlib import Path
import concurrent.futures
import gzip
import hashlib
import json
import re
import time
import urllib.request
import pandas as pd

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SOFT_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287808/soft/GSE287808_family.soft.gz"

def download(url, path):
    if not path.exists():
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=60) as response:
                    payload = response.read()
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(payload)
                break
            except Exception:
                if attempt == 2:
                    raise
                time.sleep(1 + attempt)
    payload = path.read_bytes()
    return {"url": url, "local_path": str(path.relative_to(ROOT)),
            "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}

def main():
    DATA.mkdir(exist_ok=True, parents=True)
    # A distributed analysis bundle includes the original hashes. Refuse a
    # changed public file instead of silently replacing the archived provenance.
    expected_path = ROOT / "download_manifest.json"
    expected = ({r["url"]: r for r in json.loads(expected_path.read_text())}
                if expected_path.exists() else {})
    download(SOFT_URL, DATA / "GSE287808_family.soft.gz")
    soft = gzip.decompress((DATA / "GSE287808_family.soft.gz").read_bytes()).decode()
    records, jobs = [], []
    for block in soft.split("^SAMPLE = ")[1:]:
        lines = block.splitlines()
        gsm = lines[0].strip()
        fields = {}
        for line in lines[1:]:
            if " = " in line:
                k, v = line.split(" = ", 1)
                fields.setdefault(k, []).append(v)
        urls = [v.replace("ftp://", "https://", 1) for k, vs in fields.items()
                if k.startswith("!Sample_supplementary_file") for v in vs]
        if not any("BRC-seq" in t or "BCR-seq" in t for t in fields.get("!Sample_title", [])):
            continue
        title = fields["!Sample_title"][0]
        characteristics = dict(v.split(": ", 1) for v in fields.get("!Sample_characteristics_ch1", []) if ": " in v)
        rec = {"sample_id": gsm, "title": title,
               "donor_id": re.sub(r"_(Blood|Nasal).*", "", title),
               "tissue": characteristics.get("tissue", ""),
               "group": characteristics.get("treatment", "")}
        for url in urls:
            filename = url.rsplit("/", 1)[-1]
            if filename.endswith("all_contig_annotations.csv.gz"):
                rec["annotations"] = str(Path("data") / gsm / "all_contig_annotations.csv")
                jobs.append((url, DATA / gsm / filename, DATA / gsm / "all_contig_annotations.csv"))
            elif filename.endswith("all_contig.fasta.gz"):
                rec["fasta"] = str(Path("data") / gsm / "all_contig.fasta")
                jobs.append((url, DATA / gsm / filename, DATA / gsm / "all_contig.fasta"))
        assert "annotations" in rec and "fasta" in rec, rec
        records.append(rec)
    assert len(records) == 34, len(records)
    pd.DataFrame(records).to_csv(ROOT / "sample_manifest.csv", index=False)
    def one(job):
        url, path, dest = job
        result = download(url, path)
        if expected:
            if url not in expected:
                raise ValueError(f"URL absent from the original input manifest: {url}")
            if (result["sha256"] != expected[url]["sha256"]
                or result["bytes"] != expected[url]["bytes"]):
                raise ValueError(f"Input changed relative to archived provenance: {url}")
        dest.write_bytes(gzip.decompress(path.read_bytes()))
        return result
    downloaded = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for i, result in enumerate(pool.map(one, jobs), 1):
            downloaded.append(result)
            print(f"{i}/{len(jobs)} {result['local_path']} {result['bytes']}", flush=True)
    (ROOT / "download_manifest.json").write_text(json.dumps(downloaded, indent=2))
    print(pd.DataFrame(records).groupby(["group", "tissue"]).size().to_string(), flush=True)

if __name__ == "__main__":
    main()
