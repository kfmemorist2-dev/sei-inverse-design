"""Build standalone interactive 3D SVG viewer comparing baseline straight pillars vs flared funnel vs dual-flared hourglass & core-shell sheath using exact 64^3 V100 multiphysics results."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from run_v100_wave2_nextgen_blueprints import build_nextgen_topology
from run_v100_wave3_debonding_and_pareto import build_coreshell_hourglass

ATLAS_DIR = ROOT / "results/v100_3gpu_atlas_20261127"
OUT_HTML = ROOT.parent / "sei_retro_synthesis_review/sei-nextgen-hourglass-coreshell-atlas.html"


def build_viewer() -> None:
    s0 = json.loads((ATLAS_DIR / "shard0_topology_atlas.json").read_text(encoding="utf-8"))["results"]
    s2 = json.loads((ATLAS_DIR / "shard2_64cube_robust_pareto.json").read_text(encoding="utf-8"))["results"]
    w2_0 = json.loads((ATLAS_DIR / "wave2_shard0_hourglass_64cube.json").read_text(encoding="utf-8"))["results"]
    w2_2 = json.loads((ATLAS_DIR / "wave2_shard2_synergistic_coreshell_64cube.json").read_text(encoding="utf-8"))["results"]

    w3_debond = {}
    w3_file = ATLAS_DIR / "wave3_shard0_debonding_64cube.json"
    if w3_file.exists():
        for r in json.loads(w3_file.read_text(encoding="utf-8"))["results"]:
            w3_debond[r["blueprint"]] = r

    s2_map = {r["topology"]: r for r in s2 if abs(r["beta_vol_fraction"] - 0.125) < 1e-4}
    s0_map = {
        (r["topology"], round(r["top_outlet_occlusion"], 2)): r
        for r in s0
        if abs(r["beta_vol_fraction"] - 0.125) < 1e-4
    }
    w2_0_map = {
        (r["topology"], round(r["top_outlet_occlusion"], 2)): r
        for r in w2_0
        if abs(r["beta_vol_fraction"] - 0.125) < 1e-4
    }
    w2_2_map = {round(r["top_outlet_occlusion"], 2): r for r in w2_2}

    nvox = 12  # crisp 12^3 interactive isometric display paired with exact 64^3 physics numbers
    models = []
    specs = [
        ("standard_pillars_8", "基准直柱 (8柱 · 12.5% β)", "standard_pillars_8_LiF111"),
        ("flared_funnel_8", "单端顶部喇叭口 (8柱 · 12.5% β)", "flared_funnel_8_LiF111"),
        ("hourglass_dual_flared_4x4", "双端沙漏微柱阵 (4×4 · 12.5% β)", "hourglass_dual_flared_4x4_LiF111"),
        ("hourglass_coreshell_SG31", "双端沙漏 + 6.25% SG31-Li₃PO₄ 护套", "hourglass_coreshell_SG31_6p25_LiF111"),
    ]

    for key, title, deb_key in specs:
        base_mask = (
            build_coreshell_hourglass(nvox, 0.125, 0.0625, 0.0)
            if key == "hourglass_coreshell_SG31"
            else build_nextgen_topology(key, nvox, 0.125, 0.0)
        )
        base_top_beta = set(np.flatnonzero(base_mask[-2:].ravel() == 1).tolist())

        for occ in (0.0, 0.25, 0.50):
            mask = (
                build_coreshell_hourglass(nvox, 0.125, 0.0625, occ)
                if key == "hourglass_coreshell_SG31"
                else build_nextgen_topology(key, nvox, 0.125, occ)
            )
            beta_idx = np.flatnonzero(mask.ravel() == 1).tolist()
            sheath_idx = np.flatnonzero(mask.ravel() == 2).tolist()
            cur_top_beta = set(np.flatnonzero(mask[-2:].ravel() == 1).tolist())
            offset_top = (nvox - 2) * nvox * nvox
            blocked_idx = [offset_top + i for i in sorted(base_top_beta - cur_top_beta)]

            if key in ("standard_pillars_8", "flared_funnel_8"):
                if occ == 0.25 and key in s2_map:
                    m64 = s2_map[key]["grid_convergence_32_48_64"]["grid_64"]
                    pass27 = s2_map[key]["uncertainty_27corner_pass_rate"]
                else:
                    m64 = s0_map[(key, occ)]["LiF_111_metrics"]
                    pass27 = s2_map[key]["uncertainty_27corner_pass_rate"] if (occ == 0.25 and key in s2_map) else None
            elif key == "hourglass_dual_flared_4x4":
                row = w2_0_map[(key, occ)]
                m64 = row["metrics_64cube_LiF111"]
                pass27 = row["uncertainty_27corner_pass_rate"]
            else:
                row = w2_2_map[occ]
                m64 = row["metrics_64cube_LiF111"]
                pass27 = w2_0_map[("hourglass_dual_flared_4x4", occ)]["uncertainty_27corner_pass_rate"]

            deb_eps = None
            if deb_key in w3_debond:
                deb_eps = w3_debond[deb_key]["griffith_debonding_limits_a0_5nm"]["Wsep_0p632_J_m2_LiF_bound"]["critical_biaxial_strain_pct"]

            models.append(dict(
                key=key,
                title=title,
                occ=occ,
                n=nvox,
                beta=beta_idx,
                sheath=sheath_idx,
                blocked=blocked_idx,
                E_z_GPa=m64["E_z_GPa"],
                beta_s1_GPa=m64["beta_tension_p95_GPa_at_1GPa"],
                ionic=m64["ionic"],
                pass27=pass27,
                debond_strain_pct=deb_eps,
            ))

    html = f"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>下一代三维复合 SEI · 双端沙漏与核壳护套 64³ 多物理场图谱</title>
<style>
:root {{ color-scheme:light dark; --bg:Canvas; --fg:CanvasText; --border:GrayText; --beta:#1974b5; --sheath:#2a9d6f; --blocked:#db7e27; --outer:#6b5ca5; }}
body {{ margin:20px auto; max-width:920px; padding:0 16px; font:15px/1.5 system-ui,-apple-system,sans-serif; background:var(--bg); color:var(--fg); }}
h2 {{ margin:0 0 6px; font-size:1.25rem; }}
.controls {{ display:flex; flex-wrap:wrap; gap:12px 18px; align-items:end; margin:10px 0; }}
label {{ display:grid; gap:4px; font-size:.86rem; }}
select,input {{ font:inherit; padding:4px 6px; }}
.cards {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(168px,1fr)); gap:10px; margin:10px 0; }}
.card {{ border:1px solid color-mix(in srgb,var(--border) 40%,transparent); border-radius:8px; padding:8px 10px; }}
.card .k {{ font-size:.78rem; opacity:.78; }}
.card .v {{ font-size:1.05rem; font-weight:600; margin-top:2px; }}
.pass {{ color:#1d8348; }} .fail {{ color:#c0392b; }}
svg {{ display:block; width:100%; height:410px; border:1px solid color-mix(in srgb,var(--border) 28%,transparent); border-radius:8px; }}
.legend {{ display:flex; flex-wrap:wrap; gap:14px; font-size:.84rem; margin-top:8px; }}
.sw {{ display:inline-block; width:.85em; height:.85em; vertical-align:-1px; margin-right:4px; border-radius:2px; }}
</style>
<body>
<h2>下一代三维复合 SEI · 64³ (98.3万自由度 V100 FP64) 拓扑—抗堵塞—防枝晶—防脱粘对比</h2>
<div class="controls">
  <label>三维内层拓扑构型
    <select id="topo">
      <option value="hourglass_dual_flared_4x4">双端沙漏微柱阵 (4×4 · 12.5% β-Li₃N) [推荐最优]</option>
      <option value="hourglass_coreshell_SG31">双端沙漏 + 6.25% SG31-Li₃PO₄ 耐HF护套</option>
      <option value="flared_funnel_8">单端顶部喇叭口 (8柱 · 12.5% β-Li₃N)</option>
      <option value="standard_pillars_8">第一代基准直柱 (8柱 · 12.5% β-Li₃N)</option>
    </select>
  </label>
  <label>顶部出口 HF/LiF 堵塞比例
    <select id="occ">
      <option value="0">0%（无堵塞）</option>
      <option value="0.25" selected>25%（四分之一出口堵塞）</option>
      <option value="0.5">50%（一半出口重度堵塞）</option>
    </select>
  </label>
  <label>20 nm 湿态外层电导率
    <select id="outer">
      <option value="1.0e-06" selected>1.0 × 10⁻⁶ S/cm（低电导严苛工况）</option>
      <option value="2.0e-06">2.0 × 10⁻⁶ S/cm（基准湿态工况）</option>
    </select>
  </label>
  <label>显示护套体素
    <select id="showSheath"><option value="1" selected>半透明显示</option><option value="0">隐藏护套看内部通道</option></select>
  </label>
  <label>视角旋转 <span id="angTxt">36°</span>
    <input id="rot" type="range" min="0" max="180" value="36">
  </label>
</div>
<div class="cards" id="metrics"></div>
<svg id="view" role="img" aria-label="三维复合 SEI 体素交互图"><g id="scene"></g></svg>
<div class="legend">
  <span><i class="sw" style="background:var(--beta)"></i>β-Li₃N 快速锂通道 (12.5 vol%)</span>
  <span><i class="sw" style="background:var(--sheath)"></i>SG31-Li₃PO₄ 耐HF护套 (6.25 vol%)</span>
  <span><i class="sw" style="background:var(--blocked)"></i>顶部被 HF→LiF 封堵的原出口</span>
  <span><i class="sw" style="background:var(--outer)"></i>顶部 20 nm 连续柔顺外层</span>
</div>
<script id="data" type="application/json">{json.dumps(models, ensure_ascii=False)}</script>
<script>
(() => {{
  const data = JSON.parse(document.getElementById('data').textContent);
  const elTopo = document.getElementById('topo');
  const elOcc = document.getElementById('occ');
  const elOuter = document.getElementById('outer');
  const elSheath = document.getElementById('showSheath');
  const elRot = document.getElementById('rot');
  const svg = document.getElementById('view');
  const scene = document.getElementById('scene');
  const cards = document.getElementById('metrics');
  const faces = [
    [[0,0,0],[0,0,1],[0,1,1],[0,1,0]],
    [[1,0,0],[1,1,0],[1,1,1],[1,0,1]],
    [[0,0,0],[1,0,0],[1,0,1],[0,0,1]],
    [[0,1,0],[0,1,1],[1,1,1],[1,1,0]],
    [[0,0,0],[0,1,0],[1,1,0],[1,0,0]],
    [[0,0,1],[1,0,1],[1,1,1],[0,1,1]]
  ];
  const offs = [[-1,0,0],[1,0,0],[0,-1,0],[0,1,0],[0,0,-1],[0,0,1]];

  function render() {{
    const m = data.find(d => d.key === elTopo.value && Math.abs(d.occ - Number(elOcc.value)) < 1e-3);
    if (!m) return;
    const ion = m.ionic[elOuter.value];
    const pass = ion.passes_10ohm_cm2;
    const p27 = m.pass27 != null ? (m.pass27 * 100).toFixed(1) + '%' : '—';
    const deb = m.debond_strain_pct != null ? m.debond_strain_pct.toFixed(2) + '%' : '计算中';
    cards.innerHTML = [
      ['64³ 膜面电阻 ASR', `<span class="${{pass?'pass':'fail'}}">${{ion.ASR_ohm_cm2.toFixed(2)}} Ω·cm² (${{pass?'达标 ≤10':'超标 &gt;10'}})</span>`],
      ['锂侧电流集中度 pk/mean', `${{ion.Li_inlet_peak_to_mean.toFixed(2)}}×`],
      ['法向模量 E_z (LiF [111])', `${{m.E_z_GPa.toFixed(1)}} GPa (≥100)`],
      ['27角点不确定性通过率', p27],
      ['临界双轴循环脱粘应变', deb]
    ].map(([k,v]) => `<div class="card"><div class="k">${{k}}</div><div class="v">${{v}}</div></div>`).join('');

    const N = m.n, outZ = N + 3;
    const w = svg.clientWidth || 860, h = svg.clientHeight || 410;
    const s = Math.min(w / (N * 2.2), h / (N * 1.9));
    const a = Number(elRot.value) * Math.PI / 180;
    document.getElementById('angTxt').textContent = elRot.value + '°';
    const proj = ([x,y,z]) => {{
      const u = (x - N/2) * Math.cos(a) - (y - N/2) * Math.sin(a);
      const v = (x - N/2) * Math.sin(a) + (y - N/2) * Math.cos(a);
      return [w/2 + s*u, h*0.69 + s*(v*0.42 - z*0.80), v*0.82 + z*0.43];
    }};
    const pts = p => p.map(q => proj(q).slice(0,2).map(n => n.toFixed(1)).join(',')).join(' ');
    const poly = (p, fill, op, st='none') => `<polygon points="${{pts(p)}}" fill="${{fill}}" fill-opacity="${{op}}" stroke="${{st}}" stroke-width="0.6"/>`;
    const line = (p,q,c) => `<polyline points="${{pts([p,q])}}" fill="none" stroke="${{c}}" stroke-width="0.9"/>`;
    const box = (z0,z1,c) => [[0,0],[N,0],[N,N],[0,N]].map(([x,y]) => line([x,y,z0],[x,y,z1],c)).join('');
    const plane = (z,c,op) => poly([[0,0,z],[N,0,z],[N,N,z],[0,N,z]],c,op,c);

    const betaSet = new Set(m.beta);
    const sheathSet = elSheath.value === '1' ? new Set(m.sheath) : new Set();
    const blkSet = new Set(m.blocked);
    const items = [];

    function pushVoxels(vset, color, ops, stroke) {{
      for (const idx of vset) {{
        const x = idx % N, y = Math.floor(idx / N) % N, z = Math.floor(idx / (N*N));
        faces.forEach((f, i) => {{
          const [dx,dy,dz] = offs[i];
          const nx=x+dx, ny=y+dy, nz=z+dz;
          if (nx>=0 && nx<N && ny>=0 && ny<N && nz>=0 && nz<N && vset.has(nz*N*N + ny*N + nx)) return;
          const verts = f.map(([ix,iy,iz]) => [x+ix, y+iy, z+iz]);
          const depth = verts.reduce((acc,v) => acc + proj(v)[2], 0) / 4;
          items.push([depth, poly(verts, color, ops[i], stroke)]);
        }});
      }}
    }}
    pushVoxels(betaSet, 'var(--beta)', [0.82,0.82,0.68,0.68,0.92,0.92], 'var(--bg)');
    if (sheathSet.size) pushVoxels(sheathSet, 'var(--sheath)', [0.28,0.28,0.24,0.24,0.34,0.34], 'none');
    pushVoxels(blkSet, 'var(--blocked)', [0.88,0.88,0.80,0.80,0.95,0.95], 'var(--bg)');
    items.sort((a,b) => a[0] - b[0]);

    scene.innerHTML = plane(0,'var(--border)',0.22) + box(0,N,'var(--border)') +
      items.map(x => x[1]).join('') + plane(N,'var(--border)',0.04) +
      box(N,outZ,'var(--outer)') + plane(outZ,'var(--outer)',0.14);
  }}
  [elTopo, elOcc, elOuter, elSheath].forEach(e => e.addEventListener('change', render));
  elRot.addEventListener('input', render);
  new ResizeObserver(render).observe(svg);
  render();
}})();
</script>
</body></html>
"""
    OUT_HTML.write_text(html, encoding="utf-8")
    print("Wrote viewer:", OUT_HTML, f"({OUT_HTML.stat().st_size} bytes)")


if __name__ == "__main__":
    build_viewer()
