#!/usr/bin/env python3
"""Prepare a LiF|Li2O periodic-laminate model-screening probe package.

Method (honest, reproducible): load the VERIFIED 20261105 LiF|Li2S probe
deployment/periodic_fraction_probe_v1/geometries.extxyz (27 frames) and make
an explicit S->O element substitution, carrying over lattice vectors, atom
positions, registry offsets, phase layout, interface masks, cell, and
target/actual fractions unchanged. The original generator script is not
available, so construction conventions are inferred from the parent package;
the Li2O phase therefore carries Li2S-lattice strain. This probe is for
inter-model force-disagreement screening only (DFT query prioritisation),
not property ranking or production admission.
"""
import argparse
import hashlib
import json
from pathlib import Path

import ase.io


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def split_frames(text):
    """Split a concatenated extxyz's text into per-frame text blocks.

    Boundary: a line whose sole content is an integer (atom count).
    """
    lines = text.splitlines(keepends=True)
    frames = []
    cur = []
    for ln in lines:
        stripped = ln.strip()
        if cur and stripped.isdigit() and len(stripped) < 8:
            frames.append("".join(cur))
            cur = [ln]
        else:
            cur.append(ln)
            if stripped.isdigit() and len(cur) == 1 and cur[0].strip() == stripped:
                continue
    if cur:
        frames.append("".join(cur))
    return frames


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", type=Path, required=True)
    ap.add_argument("--out-package", required=True)
    args = ap.parse_args()
    root = args.project.resolve()
    parent = root / "deployment/periodic_fraction_probe_v1"
    parent_meta = json.loads((parent / "manifest.json").read_text())
    if sha(parent / "geometries.extxyz") != parent_meta["file_sha256"]:
        raise SystemExit("parent geometries.extxyz hash mismatch")

    frames = ase.io.read(parent / "geometries.extxyz", index=":", format="extxyz")
    if len(frames) != parent_meta["structures"]:
        raise SystemExit(f"parent frame count {len(frames)} != manifest {parent_meta['structures']}")

    out = root / args.out_package
    if out.exists():
        raise SystemExit(f"package already exists: {out}")
    out.mkdir(parents=True)

    blocks = []
    per_frame = {}
    for f in frames:
        sym = f.get_chemical_symbols()
        if "S" not in sym:
            raise SystemExit("parent frame without S")
        if "O" in sym:
            raise SystemExit("parent frame already contains O")
        new = f.copy()
        new.set_chemical_symbols(["O" if s == "S" else s for s in sym])
        info = dict(f.info)
        case = info["case"]
        info["systems"] = "LiF|Li2O"
        info["substitution_of"] = case
        info["parent_package_sha256"] = parent_meta["file_sha256"]
        info.pop("source_sha256", None)
        new.info = info
        tmp = out / "_frame.xyz"
        ase.io.write(tmp, new, format="extxyz")
        structural_hash = hashlib.sha256(tmp.read_text().encode()).hexdigest()
        info["source_sha256"] = structural_hash
        new.info = info
        ase.io.write(tmp, new, format="extxyz")
        block = tmp.read_text()
        blocks.append(block)
        per_frame[case] = hashlib.sha256(block.encode()).hexdigest()
    (out / "_frame.xyz").unlink(missing_ok=True)

    full = "".join(blocks)
    (out / "geometries.extxyz").write_text(full)

    # verify split round-trip
    parts = split_frames(full)
    if len(parts) != len(frames):
        raise SystemExit(f"frame split mismatch: {len(parts)} != {len(frames)}")

    # round-trip validation of the new package
    reread = ase.io.read(out / "geometries.extxyz", index=":", format="extxyz")
    if len(reread) != len(frames):
        raise SystemExit("round-trip frame count mismatch")
    for old, new in zip(frames, reread):
        ncomp = {s: new.get_chemical_symbols().count(s) for s in {"Li", "O", "F"}}
        if new.info.get("case") != old.info.get("case"):
            raise SystemExit("case mismatch")
        if ncomp.get("Li", 0) != old.get_chemical_symbols().count("Li"):
            raise SystemExit("Li count changed")
        parent_keys = set(old.info.keys())
        new_keys = set(new.info.keys())
        if not parent_keys.issubset(new_keys):
            raise SystemExit(f"info keys lost for {old.info.get('case')}: {sorted(parent_keys - new_keys)}")
        if "S" in new.get_chemical_symbols():
            raise SystemExit("residual S")
        tgt = new.info.get("target_fraction")
        act = new.info.get("actual_fraction")
        if abs(float(new.info["actual_fraction"]) - float(old.info["actual_fraction"])) > 1e-9:
            raise SystemExit(f"actual_fraction changed: {case}")
        if not new.arrays["interface_mask"].any():
            raise SystemExit(f"empty interface mask: {case}")
        if len(new) != len(old):
            raise SystemExit("atom count changed")

    manifest = {
        "structures": len(frames),
        "file_sha256": sha(out / "geometries.extxyz"),
        "systems": "LiF|Li2O (S->O element substitution of verified 20261105 LiF|Li2S probe)",
        "parent_package_sha256": parent_meta["file_sha256"],
        "parent_source_manifest_sha256": parent_meta.get("source_manifest_sha256"),
        "masks_include_both_periodic_interfaces": parent_meta.get("masks_include_both_periodic_interfaces"),
        "reference_DFT_labels": 0,
        "frames_sha256": per_frame,
        "scope": ("DFT query priority only; not property ranking. Explicit S->O element substitution: "
                  "lattice, positions, registry offsets, phase layout, interface masks, cell and "
                  "target/actual fractions carried over unchanged from the LiF|Li2S parent; Li2O phase "
                  "carries Li2S-lattice strain. Construction conventions inferred from the parent package "
                  "because the original generator script is unavailable; ranking comparability to the "
                  "parent batch only modulo this caveat."),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))

    print(json.dumps({
        "package": str(out),
        "structures": len(frames),
        "file_sha256": manifest["file_sha256"],
        "bytes": (out / "geometries.extxyz").stat().st_size,
        "sample_cases": list(per_frame)[:3],
        "frames_sha256_count": len(per_frame),
    }, indent=2))


if __name__ == "__main__":
    main()

