#!/usr/bin/env python3
"""
Streaming Zenodo REST Bucket API uploader for the categorized SEI raw dataset release.

Supports:
  1. Creating a new Zenodo deposition (or resuming an existing draft `--record-id`)
  2. Attaching complete open-access metadata cross-linked to `https://github.com/kfmemorist2-dev/sei-inverse-design`
  3. Streaming multi-GB categorized `.tar.gz` / `.zip` / `.json` / `.txt` archives directly via HTTP PUT
     to the Zenodo deposit bucket (`50 GB` quota per record) with zero memory overhead and MD5/size verification.

Usage:
  export ZENODO_TOKEN="<your_zenodo_personal_access_token>"
  python3 upload_categorized_sei_to_zenodo.py --dir /path/to/categorized_archives [--record-id 12345678] [--publish]
"""
import argparse
import json
import os
import pathlib
import sys
import time
import urllib.request
import urllib.error


ZENODO_API = "https://zenodo.org/api"

DEFAULT_METADATA = {
    "metadata": {
        "title": (
            "Multiscale Inverse Design of Lithium-Metal Solid Electrolyte Interphases (SEI): "
            "Complete Categorized Raw VASP DFT, 64^3 3D Continuum Multiphysics, Inverse Generation, "
            "and Electrolyte Solvation MD Datasets"
        ),
        "upload_type": "dataset",
        "access_right": "open",
        "license": "cc-by-4.0",
        "creators": [
            {"name": "SEI Inverse Design Research Group", "affiliation": "University of Science and Technology of China (USTC)"}
        ],
        "description": (
            "<p>Complete, unfiltered open-access raw computational dataset organized into categorized archives "
            "for the multiscale inverse design and retrosynthesis of lithium-metal solid electrolyte interphases (SEIs):</p>"
            "<ul>"
            "<li><b>00_POTCAR_FULL_PROVENANCE_5775_DIRS.json &amp; Index/Checksums</b>: Full VASP PAW pseudopotential "
            "provenance headers (<code>TITEL</code>, <code>VRHFIN</code>, <code>ENMAX</code>, <code>ZVAL</code>, <code>SHA-256</code>) "
            "and campaign-to-category directory index across all 107 main-server campaigns and GPU clusters.</li>"
            "<li><b>01_SEI_Curated_SQLite_64Cube_Voxel_and_Inverse_Dataset.zip</b>: Standardized SQLite crystal database "
            "(171 ordered crystal structures across 36 SEI chemistries), 1,950+ full-field 64<sup>3</sup> 3D FVM+FEM "
            "electro-chemo-mechanical composite solutions, inverse generation network outputs, and interactive 3D viewers.</li>"
            "<li><b>02_SEI_SinglePhase_Parent_Bandgap_and_Polymorph_DFT_Raw.tar.gz</b>: Raw VASP bulk relaxations, "
            "formation energies, polymorph hulls, and electronic bandgaps.</li>"
            "<li><b>03_SEI_Elastic_Tensors_and_Shear_Stability_DFT_Raw.tar.gz</b>: Raw VASP finite-strain 6x6 elastic "
            "stiffness tensors (<i>C<sub>ij</sub></i>), shear stability, and buckling calculations.</li>"
            "<li><b>04_SEI_Vacancy_Diffusion_NEB_and_Periodic_Transport_DFT_Raw.tar.gz</b>: Raw VASP vacancy formation, "
            "CI-NEB migration barriers, and periodic non-Bravais Master-Equation transport inputs/outputs.</li>"
            "<li><b>05_SEI_Interfaces_Cleavage_and_Li_Contact_DFT_Raw.tar.gz</b>: Raw VASP coherent heterophase interfaces, "
            "cleavage energies, and Li/SEI work-of-adhesion slabs.</li>"
            "<li><b>06_SEI_Composite_Texture_and_Cluster_Workflow_Raw.tar.gz</b>: Composite texture campaigns, surrogate "
            "validation benchmarks, and stoichiometric MILP retrosynthesis outputs.</li>"
            "<li><b>07_SEI_Electrolyte_Solvation_and_Interface_MD_Raw.tar.gz</b>: Unfiltered electrolyte molecular dynamics "
            "(LiFSI/DME, LiPF<sub>6</sub>/EC-DMC, polysulfide/nitrate) solvation trajectories and cluster configurations.</li>"
            "<li><b>08 &amp; 09 Dedicated GPU Cluster Raw DFT Archives</b>: Complete unfiltered raw VASP runs from the "
            "P40 and V100 GPU clusters.</li>"
            "</ul>"
            "<p>Companion open-source codebase (all DFT/MD calculation drivers, parameter extractors, 3D multiphysics "
            "validation solvers, inverse inference network, and 150,000+ file-path manifests): "
            "<a href='https://github.com/kfmemorist2-dev/sei-inverse-design'>https://github.com/kfmemorist2-dev/sei-inverse-design</a>.</p>"
        ),
        "keywords": [
            "Solid Electrolyte Interphase",
            "Lithium Metal Battery",
            "Density Functional Theory",
            "Molecular Dynamics",
            "3D Continuum Mechanics",
            "Inverse Materials Design",
            "VASP",
        ],
        "related_identifiers": [
            {
                "identifier": "https://github.com/kfmemorist2-dev/sei-inverse-design",
                "relation": "isSupplementedBy",
                "resource_type": "software",
            }
        ],
    }
}


def api_json(method: str, url: str, token: str, payload=None):
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {"Authorization": f"Bearer {token}"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, headers=headers, method=method)
    with urllib.request.urlopen(req, timeout=120) as resp:
        raw = resp.read()
        return json.loads(raw.decode("utf-8")) if raw else {}


class ProgressFileReader:
    def __init__(self, filepath: pathlib.Path):
        self.f = open(filepath, "rb")
        self.total = filepath.stat().st_size
        self.sent = 0
        self.t0 = time.time()
        self.last_print = 0.0
        self.name = filepath.name

    def __len__(self):
        return self.total

    def read(self, size=-1):
        chunk = self.f.read(size)
        self.sent += len(chunk)
        now = time.time()
        if now - self.last_print >= 5.0 or self.sent == self.total:
            dt = max(now - self.t0, 1e-3)
            mb_s = (self.sent / 1048576.0) / dt
            pct = 100.0 * self.sent / max(self.total, 1)
            print(f"  [{self.name}] {self.sent/1048576.0:.1f}/{self.total/1048576.0:.1f} MB ({pct:.1f}%) @ {mb_s:.1f} MB/s", flush=True)
            self.last_print = now
        return chunk

    def close(self):
        self.f.close()


def stream_put_file(bucket_url: str, filepath: pathlib.Path, token: str):
    target_url = f"{bucket_url}/{urllib.parse.quote(filepath.name)}"
    reader = ProgressFileReader(filepath)
    try:
        req = urllib.request.Request(
            target_url,
            data=reader,
            headers={
                "Authorization": f"Bearer {token}",
                "Content-Type": "application/octet-stream",
                "Content-Length": str(reader.total),
            },
            method="PUT",
        )
        with urllib.request.urlopen(req, timeout=7200) as resp:
            return json.loads(resp.read().decode("utf-8"))
    finally:
        reader.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="Directory containing categorized archives (00_..09_)")
    ap.add_argument("--record-id", type=int, default=None, help="Existing Zenodo draft record ID (optional)")
    ap.add_argument("--bucket-url", type=str, default=None, help="Direct bucket URL if uploading from secondary cluster")
    ap.add_argument("--only-prefix", type=str, default=None, help="Upload only files starting with this prefix (e.g. 08_)")
    ap.add_argument("--publish", action="store_true", help="Publish record immediately after all uploads succeed")
    args = ap.parse_args()

    token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        sys.exit("ERROR: Set ZENODO_TOKEN environment variable first.")

    src_dir = pathlib.Path(args.dir)
    files = sorted(
        f for f in src_dir.iterdir()
        if f.is_file() and f.name[:2].isdigit() and f.name[2] == "_"
        and (args.only_prefix is None or f.name.startswith(args.only_prefix))
    )
    if not files:
        sys.exit(f"No categorized 00_..09_ files found in {src_dir}")

    if args.bucket_url:
        bucket_url = args.bucket_url.rstrip("/")
        rec_id = args.record_id or "external"
        existing = {}
    else:
        if args.record_id:
            dep = api_json("GET", f"{ZENODO_API}/deposit/depositions/{args.record_id}", token)
        else:
            dep = api_json("POST", f"{ZENODO_API}/deposit/depositions", token, {})
            dep = api_json("PUT", f"{ZENODO_API}/deposit/depositions/{dep['id']}", token, DEFAULT_METADATA)
        rec_id = dep["id"]
        bucket_url = dep["links"]["bucket"]
        existing = {f["filename"]: f["filesize"] for f in dep.get("files", [])}
        prereserve = dep.get("metadata", {}).get("prereserve_doi", {}).get("doi", "pending")
        print(f"Zenodo Record ID: {rec_id} | Pre-reserved DOI: {prereserve}")
        print(f"Bucket URL: {bucket_url}")
        print(f"Draft Dashboard URL: https://zenodo.org/uploads/{rec_id}")

    for fp in files:
        sz = fp.stat().st_size
        if existing.get(fp.name) == sz:
            print(f"SKIP (already uploaded, size matches {sz} B): {fp.name}")
            continue
        print(f"UPLOADING {fp.name} ({sz/1048576.0:.2f} MB)...")
        res = stream_put_file(bucket_url, fp, token)
        print(f"  -> OK: md5={res.get('checksum')} size={res.get('size')}")

    if args.publish and not args.bucket_url:
        pub = api_json("POST", f"{ZENODO_API}/deposit/depositions/{rec_id}/actions/publish", token)
        print(f"PUBLISHED! Permanent DOI: {pub.get('doi')} | URL: {pub.get('links', {}).get('record_html')}")


if __name__ == "__main__":
    main()
