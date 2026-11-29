"""Publish the independently audited oxalate elastic points in the active GPU queue."""
import json
import subprocess
from recover_node_failed_SEI_20261118 import ROOT, DEST, REMOTE, QUEUE, remote, sha, save

package = ROOT / "deployment/sei_ready_parent_elastic_GPU_20261116_batch5"
local = json.loads((ROOT / QUEUE).read_bytes())
current = json.loads(remote(f"cat {REMOTE}/{QUEUE}"))
assert len(current["tasks"]) == 540
assert set(t["id"] for t in current["tasks"]) <= set(t["id"] for t in local["tasks"])
points = [t for t in local["tasks"] if t["package"] == package.name]
assert len(points) == 4
reference = next(t["id"] for t in points if t["point"]["label"] == "base015")
for point in points:
    if point["id"] != reference:
        point["depends_on"] = reference
subprocess.run(["scp", "-r", str(package), "battery-server:" + REMOTE + "/deployment/"], check=True)
assert remote(f"sha256sum {REMOTE}/deployment/{package.name}/manifest.json").split()[0] == sha(package / "manifest.json")
point_ids = {t["id"] for t in points}
tasks = [t for t in local["tasks"] if t["id"] not in point_ids]
assert all(t["property"] == "node_fail_parent_checkpoint_recovery" for t in tasks[:5])
tasks[5:5] = points
assert len(tasks) == len({t["id"] for t in tasks}) == 585
assert json.loads(remote(f"cat {REMOTE}/{QUEUE}")) == current
staged = DEST / "active_tasks_with_oxalate.json"
save(staged, dict(local, tasks=tasks))
remote_staged = REMOTE + "/" + QUEUE + ".oxalate_next"
subprocess.run(["scp", str(staged), "battery-server:" + remote_staged], check=True)
remote(f"mv {remote_staged} {REMOTE}/{QUEUE}")
assert remote(f"sha256sum {REMOTE}/{QUEUE}").split()[0] == sha(staged)
(ROOT / QUEUE).write_bytes(staged.read_bytes())
save(DEST / "oxalate_elastic_queue_receipt.json", {
    "queue_tasks": len(tasks), "queue_sha256": sha(staged), "oxalate_tasks": points,
    "gamma_priority_before_Cu2S": remote("scontrol show job 196947 -o"),
})
print("Published 4 oxalate elastic points and restored 41 mirrored catalog tasks, 585 in active list")
