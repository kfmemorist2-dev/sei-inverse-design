"""Preserve β-Li3N input chemistry while porting the two escape branches to P40 Slurm."""

import json
import sys
from pathlib import Path

from prepare_beta_Li3N_escape_slurm import checked, sha


ROOT = Path(__file__).resolve().parents[1]
SOURCE = "beta_Li3N_negative_direction_escape_GPU_v1"
CASE = SOURCE + "_P40"
P40_PROJECT = "<P40_ROOT>/sei_inverse_design"


def main(binary):
    source = ROOT / "deployment" / SOURCE
    submission = json.loads((ROOT / "results" / (SOURCE + "_submission.json")).read_bytes())
    old_manifest = checked((source / "manifest.json").read_bytes(), submission["manifest_sha256"])
    config = json.loads(old_manifest)
    files = {name: checked((source / name).read_bytes(), digest)
             for name, digest in config["files"].items() if not name.endswith(".sbatch")}
    files["run_beta_escape_p40_static.py"] = (ROOT / "scripts/run_beta_escape_p40_static.py").read_bytes()
    driver = files["run_endpoint.py"].decode().replace("from run_bulk_pilot import run",
                                                     "from run_beta_escape_p40_static import run")
    driver = driver.replace("from pymatgen.io.vasp import Incar\n", "").replace(
        '    template = Incar.from_file(folder / "INCAR")',
        '    template = (folder / "INCAR").read_text()',
    )
    driver = driver.replace(
        '        inc = Incar(dict(template))\n'
        '        inc.update(NSW=config["steps_per_chunk"] if relax else 0, IBRION=2 if relax else -1)\n'
        '        inc.write_file(target / "INCAR")',
        '        inc = dict(NSW=config["steps_per_chunk"] if relax else 0, IBRION=2 if relax else -1)\n'
        '        kept = [line for line in template.splitlines() if line.partition("=")[0].strip() not in inc]\n'
        '        (target / "INCAR").write_text("\\n".join(kept + [f"{k} = {v}" for k, v in inc.items()]) + "\\n")',
    )
    if "Incar(" in driver or any("expected_vacancy_site" in row for row in config["materials"]):
        raise ValueError("P40 adapter only supports the unassigned escape branches")
    driver = driver.replace("<HPC_ROOT>/sei_inverse_design", P40_PROJECT)
    start = driver.index('    with tarfile.open(config["PAW_archive"]')
    end = driver.index("    if sha(paw)", start)
    driver = driver[:start] + '    shutil.copyfile(ROOT / config["private_PAW_source"], paw)\n' + driver[end:]
    compile(driver, "run_endpoint.py", "exec")
    files["run_endpoint.py"] = driver.encode()
    files["archive_endpoint.py"] = files["archive_endpoint.py"].replace(
        b"<HPC_ROOT>/sei_inverse_design", P40_PROJECT.encode())
    batch = f"""#!/bin/bash
#SBATCH --job-name=sei_beta_escape_P40
#SBATCH --partition=gpu
#SBATCH --gres=gpu:p40:1
#SBATCH --array=0-1%2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --no-requeue
#SBATCH --output={P40_PROJECT}/logs/beta_escape_P40_%A_%a.log
set -euo pipefail
package={P40_PROJECT}/deployment/{CASE}
python={P40_PROJECT}/runtime/p40_CPU_portable_v1_20261105/bin/python
export SEI_VASP_GPU_APPROVAL={P40_PROJECT}/runtime/periodic_DFT_approved.json
archive_on_exit() {{
    status=$?
    trap - EXIT
    if "$python" "$package/archive_endpoint.py" "$status"; then
        exit "$status"
    fi
    exit 1
}}
trap archive_on_exit EXIT
"$python" "$package/run_endpoint.py"
"""
    files["run.sbatch"] = batch.encode()
    config.pop("PAW_archive")
    config.update(case=CASE, source_main_job=submission["job"], source_main_manifest_sha256=sha(old_manifest),
                  required_GPU_binary_sha256=binary,
                  private_PAW_source="runtime/private_PAW_supplement_v1/combined/Li_sv_N/POTCAR",
                  files={name: sha(payload) for name, payload in files.items()})
    files["manifest.json"] = (json.dumps(config, indent=2, allow_nan=False) + "\n").encode()
    out = ROOT / "deployment" / CASE
    out.mkdir()
    for name, payload in files.items():
        file = out / name
        file.parent.mkdir(parents=True, exist_ok=True)
        file.write_bytes(payload)
    print(sha(files["manifest.json"]))


if __name__ == "__main__":
    main(sys.argv[1])
