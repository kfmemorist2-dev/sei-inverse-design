"""True Z-Buffered Blinn-Phong 3D Sphere, Bond & Unit-Cell Ray-Shading Engine.

Produces VESTA / OVITO-style glossy 3D crystal lattices, Li+ ion migration channels,
and molecular dynamics (MD) solvation/box snapshots in pure NumPy + PIL/Matplotlib,
with crisp silhouette rims, exact depth occlusion, and bold Arial scale bars.
"""
from __future__ import annotations

import math
import numpy as np


# VESTA / CPK-inspired rich scientific element colors (RGB 0..1) and covalent/display radii (Angstrom)
ELEMENT_STYLE: dict[str, tuple[tuple[float, float, float], float]] = {
    "Li": ((0.18, 0.78, 0.56), 0.72),   # Vibrant emerald-mint Li+
    "F":  ((0.35, 0.70, 0.96), 0.58),   # Icy sky-blue F-
    "N":  ((0.18, 0.42, 0.88), 0.64),   # Cobalt blue N3-
    "O":  ((0.90, 0.24, 0.24), 0.60),   # Crimson O2-
    "S":  ((0.94, 0.78, 0.20), 0.78),   # Warm gold S2-
    "P":  ((0.56, 0.32, 0.84), 0.74),   # Violet P5+
    "C":  ((0.28, 0.32, 0.38), 0.56),   # Charcoal C
    "H":  ((0.93, 0.95, 0.98), 0.36),   # Pearl H
    "Ag": ((0.76, 0.80, 0.86), 0.86),   # Metallic silver Ag+
    "Cl": ((0.22, 0.82, 0.32), 0.76),   # Chlorine green
    "Br": ((0.65, 0.20, 0.18), 0.82),
    "I":  ((0.46, 0.16, 0.58), 0.88),
    "Mg": ((0.42, 0.84, 0.22), 0.76),
    "Al": ((0.68, 0.58, 0.64), 0.76),
    "Zn": ((0.48, 0.52, 0.72), 0.78),
    "Sn": ((0.40, 0.52, 0.52), 0.84),
    "Bi": ((0.62, 0.32, 0.72), 0.88),
    "Cu": ((0.82, 0.48, 0.22), 0.78),
}


def rotation_matrix(elev_deg: float = 20.0, azim_deg: float = -34.0) -> np.ndarray:
    el = math.radians(elev_deg)
    az = math.radians(azim_deg)
    rz = np.array([
        [math.cos(az), -math.sin(az), 0.0],
        [math.sin(az),  math.cos(az), 0.0],
        [0.0,           0.0,          1.0],
    ])
    rx = np.array([
        [1.0, 0.0,            0.0],
        [0.0, math.cos(el),  -math.sin(el)],
        [0.0, math.sin(el),   math.cos(el)],
    ])
    # Map crystal (x, y, z_up) -> camera (X_right, Y_up, Z_toward_viewer)
    remap = np.array([
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, -1.0, 0.0],
    ])
    return rx @ remap @ rz


def render_scene(
    atoms: list[tuple[str, np.ndarray]],
    bonds: list[tuple[np.ndarray, np.ndarray, tuple[float, float, float], float]] | None = None,
    cell_edges: list[tuple[np.ndarray, np.ndarray]] | None = None,
    width: int = 520,
    height: int = 520,
    elev_deg: float = 21.0,
    azim_deg: float = -34.0,
    padding_frac: float = 0.14,
    radius_scale: float = 1.0,
    fixed_angstrom_span: float | None = None,
) -> tuple[np.ndarray, float]:
    """Render atoms + bonds + unit-cell edges to an RGB uint8 image and return (img, px_per_angstrom)."""
    img = np.ones((height, width, 3), dtype=np.float32)
    zbuf = np.full((height, width), -1e9, dtype=np.float32)

    R_mat = rotation_matrix(elev_deg, azim_deg)
    pts_all = [pos for _, pos in atoms]
    if cell_edges:
        for p1, p2 in cell_edges:
            pts_all.append(p1)
            pts_all.append(p2)
    if not pts_all:
        return (img * 255).astype(np.uint8), 20.0

    arr_rot = np.array([R_mat @ p for p in pts_all], dtype=np.float64)
    cx = 0.5 * (arr_rot[:, 0].min() + arr_rot[:, 0].max())
    cy = 0.5 * (arr_rot[:, 1].min() + arr_rot[:, 1].max())
    cz = 0.5 * (arr_rot[:, 2].min() + arr_rot[:, 2].max())

    if fixed_angstrom_span is not None:
        span = fixed_angstrom_span
    else:
        span_x = max(arr_rot[:, 0].max() - arr_rot[:, 0].min(), 2.5) + 1.6
        span_y = max(arr_rot[:, 1].max() - arr_rot[:, 1].min(), 2.5) + 1.6
        span = max(span_x, span_y) / (1.0 - 2.0 * padding_frac)

    px_per_ang = min(width, height) / span

    def proj(p3: np.ndarray) -> tuple[float, float, float]:
        q = R_mat @ p3
        sx = 0.5 * width + (q[0] - cx) * px_per_ang
        sy = 0.5 * height - (q[1] - cy) * px_per_ang
        sz = (q[2] - cz) * px_per_ang
        return sx, sy, sz

    # Lighting vectors in screen/camera space (X right, Y down->up handled carefully: ny up!)
    L1 = np.array([-0.42, 0.52, 0.74], dtype=np.float32)
    L1 /= np.linalg.norm(L1)
    H1 = L1 + np.array([0.0, 0.0, 1.0], dtype=np.float32)
    H1 /= np.linalg.norm(H1)
    L2 = np.array([0.55, -0.35, 0.75], dtype=np.float32)
    L2 /= np.linalg.norm(L2)

    def draw_cylinder_3d(p1: np.ndarray, p2: np.ndarray, rgb: tuple[float, float, float], rad_ang: float, is_cell: bool = False):
        x1, y1, z1 = proj(p1)
        x2, y2, z2 = proj(p2)
        r_px = max(rad_ang * px_per_ang, 1.1 if is_cell else 1.5)
        xmin = max(int(min(x1, x2) - r_px - 1), 0)
        xmax = min(int(max(x1, x2) + r_px + 2), width)
        ymin = max(int(min(y1, y2) - r_px - 1), 0)
        ymax = min(int(max(y1, y2) + r_px + 2), height)
        if xmin >= xmax or ymin >= ymax:
            return
        dx, dy = x2 - x1, y2 - y1
        seg_len2 = dx * dx + dy * dy
        if seg_len2 < 0.25:
            return
        yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
        t = ((xx - x1) * dx + (yy - y1) * dy) / seg_len2
        t_clip = np.clip(t, 0.0, 1.0)
        px = x1 + t_clip * dx
        py = y1 + t_clip * dy
        dist2 = (xx - px) ** 2 + (yy - py) ** 2
        mask = (dist2 <= r_px * r_px) & (t >= -0.02) & (t <= 1.02)
        if not np.any(mask):
            return
        nz = np.sqrt(np.clip(1.0 - dist2[mask] / (r_px * r_px + 1e-6), 0.0, 1.0))
        z_pix = z1 + t_clip[mask] * (z2 - z1) + nz * r_px * 0.4
        z_sub = zbuf[ymin:ymax, xmin:xmax]
        vis = z_pix > z_sub[mask]
        if not np.any(vis):
            return

        # Normal perpendicular to 2D segment
        nx = (xx[mask][vis] - px[mask][vis]) / (r_px + 1e-6)
        ny = -(yy[mask][vis] - py[mask][vis]) / (r_px + 1e-6)
        nz_v = nz[vis]
        base = np.array(rgb, dtype=np.float32)
        if is_cell:
            col = base[None, :] * (0.75 + 0.25 * nz_v[:, None])
        else:
            diff1 = np.clip(nx * L1[0] + ny * L1[1] + nz_v * L1[2], 0.0, 1.0)
            spec = np.clip(nx * H1[0] + ny * H1[1] + nz_v * H1[2], 0.0, 1.0) ** 24
            shade = 0.34 + 0.56 * diff1
            col = np.clip(base[None, :] * shade[:, None] + 0.25 * spec[:, None], 0.0, 1.0)

        idx_y, idx_x = np.where(mask)
        idx_y, idx_x = idx_y[vis], idx_x[vis]
        z_sub[idx_y, idx_x] = z_pix[vis]
        img[ymin:ymax, xmin:xmax][idx_y, idx_x] = col

    if cell_edges:
        for p1, p2 in cell_edges:
            draw_cylinder_3d(p1, p2, (0.20, 0.24, 0.30), 0.055, is_cell=True)

    if bonds:
        for p1, p2, col, r_b in bonds:
            draw_cylinder_3d(p1, p2, col, r_b, is_cell=False)

    # Render Blinn-Phong spheres with exact Z-buffer occlusion & crisp silhouette edge
    for elem, pos in atoms:
        clean_el = "".join(ch for ch in elem if ch.isalpha())
        rgb, rad_a = ELEMENT_STYLE.get(clean_el, ((0.52, 0.56, 0.65), 0.72))
        r_px = max(rad_a * radius_scale * px_per_ang, 2.2)
        sx, sy, sz = proj(pos)
        xmin = max(int(sx - r_px - 1), 0)
        xmax = min(int(sx + r_px + 2), width)
        ymin = max(int(sy - r_px - 1), 0)
        ymax = min(int(sy + r_px + 2), height)
        if xmin >= xmax or ymin >= ymax:
            continue
        yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
        dx = (xx - sx) / r_px
        dy = -(yy - sy) / r_px  # +Y is up in lighting space
        r2 = dx * dx + dy * dy
        mask = r2 <= 1.0
        if not np.any(mask):
            continue
        nx = dx[mask]
        ny = dy[mask]
        nz = np.sqrt(np.clip(1.0 - r2[mask], 0.0, 1.0))
        z_pix = sz + nz * r_px
        z_sub = zbuf[ymin:ymax, xmin:xmax]
        vis = z_pix > z_sub[mask]
        if not np.any(vis):
            continue

        nx_v, ny_v, nz_v = nx[vis], ny[vis], nz[vis]
        diff1 = np.clip(nx_v * L1[0] + ny_v * L1[1] + nz_v * L1[2], 0.0, 1.0)
        diff2 = np.clip(nx_v * L2[0] + ny_v * L2[1] + nz_v * L2[2], 0.0, 1.0)
        spec = np.clip(nx_v * H1[0] + ny_v * H1[1] + nz_v * H1[2], 0.0, 1.0) ** 38
        rim = (1.0 - nz_v) ** 3.0  # Crisp VESTA/OVITO dark silhouette rim

        base = np.array(rgb, dtype=np.float32)
        shade = 0.28 + 0.62 * diff1 + 0.16 * diff2
        col = base[None, :] * shade[:, None] + 0.46 * spec[:, None]
        col = col * (1.0 - 0.52 * rim[:, None])
        col = np.clip(col, 0.0, 1.0)

        idx_y, idx_x = np.where(mask)
        idx_y, idx_x = idx_y[vis], idx_x[vis]
        z_sub[idx_y, idx_x] = z_pix[vis]
        img[ymin:ymax, xmin:xmax][idx_y, idx_x] = col

    return (img * 255.0).astype(np.uint8), float(px_per_ang)


def unit_cell_edges_from_matrix(lat: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    a, b, c = lat[0], lat[1], lat[2]
    o = np.zeros(3)
    corners = [o, a, b, c, a + b, a + c, b + c, a + b + c]
    pairs = [
        (0, 1), (0, 2), (0, 3),
        (1, 4), (1, 5), (2, 4), (2, 6), (3, 5), (3, 6),
        (4, 7), (5, 7), (6, 7),
    ]
    return [(corners[i], corners[j]) for i, j in pairs]
