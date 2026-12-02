"""
Pure-Python High-Quality 3D Scientific Rendering Studio (VESTA / Blender-Caliber)
for the SEI V3 Nature Publication Suite.

Capabilities:
  1. Conventional standard crystal unit-cell conversion (via Pymatgen SpacegroupAnalyzer)
     with boundary-atom & oxyanion-ligand completion, dual-color bonds, translucent
     coordination polyhedra + ridge edges, soft ground shadow, and 3D (a,b,c) axis triad.
  2. 2x-SSAA Z-buffered analytical 3D directional Young's modulus surface renderer E(n).
  3. Vectorized 3D Orthographic Voxel & Streamline Ray-Caster with padded smooth beveled
     normals, 3D Ambient Occlusion, translucent LiF matrix & organic seal, and 3D cone-arrow
     ion-flux streamlines.
  4. High-SSAA 3D Periodic MD Box & Solvation Shell Renderer with Li+ coordination dashed rays.
  5. 3D Isometric Multi-Layer SEI Cutaway Block Renderer (for XSEI blueprint, Step I-III
     staged synthesis, and 3-state Spontaneous vs Control vs SEI1 architectural comparison).
"""
import math
from pathlib import Path
import numpy as np
from matplotlib.colors import to_rgb
from scipy.ndimage import gaussian_filter, label as nd_label

from pymatgen.core import Structure
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from v3_nature_style import ATOM_COLORS, COMPOSITE_COLORS, ACCENT, CMAP_MODULUS

ATOM_RADII = {
    "Li": 0.60,
    "F":  0.52,
    "O":  0.53,
    "N":  0.57,
    "S":  0.68,
    "P":  0.55,
    "C":  0.47,
    "Ag": 0.72,
    "Cl": 0.66,
    "Br": 0.72,
    "I":  0.78,
    "H":  0.31,
    "B":  0.45,
    "Mg": 0.62,
    "Al": 0.57,
    "Zn": 0.64,
    "Sn": 0.70,
    "Bi": 0.76,
    "Cu": 0.64,
}


def rotation_matrix(elev_deg: float = 21.0, azim_deg: float = -36.0, roll_deg: float = 0.0) -> np.ndarray:
    el = math.radians(elev_deg)
    az = math.radians(azim_deg)
    rl = math.radians(roll_deg)
    fwd = np.array([-math.cos(el) * math.cos(az), -math.cos(el) * math.sin(az), -math.sin(el)], dtype=float)
    fwd /= np.linalg.norm(fwd)
    up_world = np.array([0.0, 0.0, 1.0], dtype=float)
    right = np.cross(fwd, up_world)
    if np.linalg.norm(right) < 1e-6:
        right = np.array([1.0, 0.0, 0.0])
    right /= np.linalg.norm(right)
    up = np.cross(right, fwd)
    up /= np.linalg.norm(up)
    if abs(rl) > 1e-6:
        c, s = math.cos(rl), math.sin(rl)
        right, up = c * right + s * up, -s * right + c * up
    return np.vstack([right, up, -fwd])


def _downsample_2x(img: np.ndarray) -> np.ndarray:
    h2, w2, c = img.shape
    return img.reshape(h2 // 2, 2, w2 // 2, 2, c).mean(axis=(1, 3))


class StudioRayEngine:
    """2x-SSAA Z-buffered analytical sphere, cylinder, cone, and triangle compositor."""

    def __init__(self, width: int, height: int, span_angstrom: float, ssaa: int = 2, bg_rgb=(1.0, 1.0, 1.0)):
        self.out_w = width
        self.out_h = height
        self.ssaa = ssaa
        self.w = width * ssaa
        self.h = height * ssaa
        self.scale = min(self.w, self.h) / float(span_angstrom)
        self.cx = self.w * 0.5
        self.cy = self.h * 0.515
        self.rgb = np.broadcast_to(np.asarray(bg_rgb, dtype=np.float32), (self.h, self.w, 3)).copy()
        self.zbuf = np.full((self.h, self.w), -1e9, dtype=np.float32)

        k = np.array([-0.46, 0.62, 0.63], dtype=np.float32)
        self.key_dir = k / np.linalg.norm(k)
        fl = np.array([0.64, -0.24, 0.73], dtype=np.float32)
        self.fill_dir = fl / np.linalg.norm(fl)

    def to_px(self, pt_cam: np.ndarray):
        return (
            self.cx + pt_cam[0] * self.scale,
            self.cy - pt_cam[1] * self.scale,
            pt_cam[2] * self.scale,
        )

    def add_ground_shadow(self, pts_cam: np.ndarray, radii_A: np.ndarray, strength: float = 0.12):
        if len(pts_cam) == 0:
            return
        min_y = float(np.min(pts_cam[:, 1] - radii_A))
        shadow_y_px = min(self.h - 5.0 * self.ssaa, self.cy - (min_y - 0.32) * self.scale)
        xs = self.cx + pts_cam[:, 0] * self.scale
        x_mid = 0.5 * (float(xs.min()) + float(xs.max()))
        rx = max(16.0, 0.54 * (float(xs.max()) - float(xs.min())) + 0.75 * self.scale)
        ry = max(4.5 * self.ssaa, 0.105 * rx)

        y0, y1 = max(0, int(shadow_y_px - 2.2 * ry)), min(self.h, int(shadow_y_px + 2.2 * ry))
        x0, x1 = max(0, int(x_mid - 1.6 * rx)), min(self.w, int(x_mid + 1.6 * rx))
        if y1 <= y0 or x1 <= x0:
            return
        yy, xx = np.mgrid[y0:y1, x0:x1]
        d2 = ((xx - x_mid) / rx) ** 2 + ((yy - shadow_y_px) / ry) ** 2
        alpha = strength * np.exp(-1.85 * d2)
        shadow_tint = np.array([0.76, 0.80, 0.87], dtype=np.float32)
        self.rgb[y0:y1, x0:x1] = (1.0 - alpha[:, :, None]) * self.rgb[y0:y1, x0:x1] + alpha[:, :, None] * shadow_tint

    def shade_normals(self, nx: np.ndarray, ny: np.ndarray, nz: np.ndarray, base_rgb: np.ndarray, metallic: float = 0.14):
        ny_c = -ny
        ndotl = np.maximum(0.0, nx * self.key_dir[0] + ny_c * self.key_dir[1] + nz * self.key_dir[2])
        ndotf = np.maximum(0.0, nx * self.fill_dir[0] + ny_c * self.fill_dir[1] + nz * self.fill_dir[2])
        hx, hy, hz = self.key_dir[0], self.key_dir[1], self.key_dir[2] + 1.0
        hm = math.sqrt(hx * hx + hy * hy + hz * hz)
        ndoth = np.maximum(0.0, (nx * hx + ny_c * hy + nz * hz) / hm)
        spec = (ndoth ** (40.0 if metallic < 0.3 else 22.0)) * (0.34 + 0.30 * metallic)
        rim = ((1.0 - np.clip(nz, 0.0, 1.0)) ** 2.6) * 0.17
        amb = 0.31
        diff = 0.61 * ndotl + 0.18 * ndotf
        if base_rgb.ndim == 1:
            col = base_rgb[None, :] * (amb + diff)[:, None] + spec[:, None] * np.array([1.0, 0.99, 0.98]) + rim[:, None] * (0.55 * base_rgb[None, :] + 0.45)
        else:
            col = base_rgb * (amb + diff)[:, None] + spec[:, None] * np.array([1.0, 0.99, 0.98]) + rim[:, None] * (0.55 * base_rgb + 0.45)
        return np.clip(col, 0.0, 1.0)

    def draw_sphere(self, pt_cam: np.ndarray, radius_A: float, color_rgb, metallic: float = 0.14, alpha: float = 1.0):
        px, py, pz = self.to_px(pt_cam)
        r = radius_A * self.scale
        if r < 0.7:
            return
        x0, x1 = max(0, int(px - r - 1)), min(self.w, int(px + r + 2))
        y0, y1 = max(0, int(py - r - 1)), min(self.h, int(py + r + 2))
        if x1 <= x0 or y1 <= y0:
            return
        yy, xx = np.mgrid[y0:y1, x0:x1]
        dx = (xx - px) / r
        dy = (yy - py) / r
        d2 = dx * dx + dy * dy
        mask = d2 <= 1.0
        if not np.any(mask):
            return
        dz = np.sqrt(np.maximum(0.0, 1.0 - d2[mask]))
        z_pix = pz + dz * r
        zb_sub = self.zbuf[y0:y1, x0:x1]
        vis = z_pix > zb_sub[mask]
        if not np.any(vis):
            return
        cols = self.shade_normals(dx[mask][vis], dy[mask][vis], dz[vis], np.asarray(color_rgb, dtype=np.float32), metallic)
        ys_m, xs_m = np.where(mask)
        ys_v, xs_v = ys_m[vis] + y0, xs_m[vis] + x0
        if alpha >= 0.995:
            self.zbuf[ys_v, xs_v] = z_pix[vis]
            self.rgb[ys_v, xs_v] = cols
        else:
            self.rgb[ys_v, xs_v] = (1.0 - alpha) * self.rgb[ys_v, xs_v] + alpha * cols

    def draw_cylinder(self, p1_cam: np.ndarray, p2_cam: np.ndarray, radius_A: float, color_rgb, metallic: float = 0.20, alpha: float = 1.0):
        x1, y1, z1 = self.to_px(p1_cam)
        x2, y2, z2 = self.to_px(p2_cam)
        r = max(0.85, radius_A * self.scale)
        xmin, xmax = max(0, int(min(x1, x2) - r - 1)), min(self.w, int(max(x1, x2) + r + 2))
        ymin, ymax = max(0, int(min(y1, y2) - r - 1)), min(self.h, int(max(y1, y2) + r + 2))
        if xmax <= xmin or ymax <= ymin:
            return
        vx, vy, vz = x2 - x1, y2 - y1, z2 - z1
        L2d_sq = vx * vx + vy * vy
        if L2d_sq < 1e-4:
            return
        yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
        wx, wy = xx - x1, yy - y1
        t = np.clip((wx * vx + wy * vy) / L2d_sq, 0.0, 1.0)
        cx_p = x1 + t * vx
        cy_p = y1 + t * vy
        dx = (xx - cx_p) / r
        dy = (yy - cy_p) / r
        d2 = dx * dx + dy * dy
        mask = d2 <= 1.0
        if not np.any(mask):
            return
        dz = np.sqrt(np.maximum(0.0, 1.0 - d2[mask]))
        z_pix = (z1 + t[mask] * vz) + dz * r * 0.65
        zb_sub = self.zbuf[ymin:ymax, xmin:xmax]
        vis = z_pix > zb_sub[mask]
        if not np.any(vis):
            return
        cols = self.shade_normals(dx[mask][vis], dy[mask][vis], dz[vis], np.asarray(color_rgb, dtype=np.float32), metallic)
        ys_m, xs_m = np.where(mask)
        ys_v, xs_v = ys_m[vis] + ymin, xs_m[vis] + xmin
        if alpha >= 0.995:
            self.zbuf[ys_v, xs_v] = z_pix[vis]
            self.rgb[ys_v, xs_v] = cols
        else:
            self.rgb[ys_v, xs_v] = (1.0 - alpha) * self.rgb[ys_v, xs_v] + alpha * cols

    def draw_cone(self, p_base_cam: np.ndarray, p_tip_cam: np.ndarray, r_base_A: float, color_rgb, metallic: float = 0.25):
        """Render 3D arrowhead cone by tapered sphere/cylinder slices."""
        for k in range(7):
            t0 = k / 7.0
            t1 = (k + 1) / 7.0
            rm = r_base_A * (1.0 - 0.5 * (t0 + t1))
            if rm * self.scale < 0.7:
                break
            q0 = (1.0 - t0) * p_base_cam + t0 * p_tip_cam
            q1 = (1.0 - t1) * p_base_cam + t1 * p_tip_cam
            self.draw_cylinder(q0, q1, rm, color_rgb, metallic=metallic)

    def draw_opaque_triangle(self, p1_cam: np.ndarray, p2_cam: np.ndarray, p3_cam: np.ndarray,
                             n1_cam: np.ndarray, n2_cam: np.ndarray, n3_cam: np.ndarray,
                             c1_rgb: np.ndarray, c2_rgb: np.ndarray, c3_rgb: np.ndarray, metallic: float = 0.22):
        """Smooth Phong-shaded Z-buffered triangle for continuous 3D tensor surfaces."""
        x1, y1, z1 = self.to_px(p1_cam)
        x2, y2, z2 = self.to_px(p2_cam)
        x3, y3, z3 = self.to_px(p3_cam)
        xmin, xmax = max(0, int(min(x1, x2, x3))), min(self.w, int(max(x1, x2, x3) + 2))
        ymin, ymax = max(0, int(min(y1, y2, y3))), min(self.h, int(max(y1, y2, y3) + 2))
        if xmax <= xmin or ymax <= ymin:
            return
        denom = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        if abs(denom) < 1e-4:
            return
        yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
        w1 = ((y2 - y3) * (xx - x3) + (x3 - x2) * (yy - y3)) / denom
        w2 = ((y3 - y1) * (xx - x3) + (x1 - x3) * (yy - y3)) / denom
        w3 = 1.0 - w1 - w2
        mask = (w1 >= -1e-4) & (w2 >= -1e-4) & (w3 >= -1e-4)
        if not np.any(mask):
            return
        bw1, bw2, bw3 = w1[mask], w2[mask], w3[mask]
        z_pix = bw1 * z1 + bw2 * z2 + bw3 * z3
        zb_sub = self.zbuf[ymin:ymax, xmin:xmax]
        vis = z_pix > zb_sub[mask]
        if not np.any(vis):
            return
        vw1, vw2, vw3 = bw1[vis], bw2[vis], bw3[vis]
        n_int = vw1[:, None] * n1_cam[None, :] + vw2[:, None] * n2_cam[None, :] + vw3[:, None] * n3_cam[None, :]
        nm = np.linalg.norm(n_int, axis=1, keepdims=True) + 1e-8
        n_int /= nm
        n_int = np.where(n_int[:, 2:3] < 0, -n_int, n_int)
        c_int = vw1[:, None] * c1_rgb[None, :] + vw2[:, None] * c2_rgb[None, :] + vw3[:, None] * c3_rgb[None, :]
        # Pass nx, -ny_cam, nz because shade_normals negates screen-ny
        cols = self.shade_normals(n_int[:, 0], -n_int[:, 1], n_int[:, 2], c_int, metallic=metallic)
        ys_m, xs_m = np.where(mask)
        ys_v, xs_v = ys_m[vis] + ymin, xs_m[vis] + xmin
        self.zbuf[ys_v, xs_v] = z_pix[vis]
        self.rgb[ys_v, xs_v] = cols

    def draw_translucent_triangle(self, p1_cam: np.ndarray, p2_cam: np.ndarray, p3_cam: np.ndarray, color_rgb, alpha: float = 0.27):
        x1, y1, z1 = self.to_px(p1_cam)
        x2, y2, z2 = self.to_px(p2_cam)
        x3, y3, z3 = self.to_px(p3_cam)
        xmin, xmax = max(0, int(min(x1, x2, x3))), min(self.w, int(max(x1, x2, x3) + 2))
        ymin, ymax = max(0, int(min(y1, y2, y3))), min(self.h, int(max(y1, y2, y3) + 2))
        if xmax <= xmin or ymax <= ymin:
            return
        denom = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        if abs(denom) < 1e-4:
            return
        yy, xx = np.mgrid[ymin:ymax, xmin:xmax]
        w1 = ((y2 - y3) * (xx - x3) + (x3 - x2) * (yy - y3)) / denom
        w2 = ((y3 - y1) * (xx - x3) + (x1 - x3) * (yy - y3)) / denom
        w3 = 1.0 - w1 - w2
        mask = (w1 >= 0.0) & (w2 >= 0.0) & (w3 >= 0.0)
        if not np.any(mask):
            return
        z_pix = w1[mask] * z1 + w2[mask] * z2 + w3[mask] * z3
        n_cam = np.cross(p2_cam - p1_cam, p3_cam - p1_cam)
        nm = np.linalg.norm(n_cam)
        if nm > 1e-8:
            n_cam /= nm
            if n_cam[2] < 0:
                n_cam = -n_cam
        else:
            n_cam = np.array([0.0, 0.0, 1.0])
        ndotl = max(0.0, float(np.dot(n_cam, self.key_dir)))
        face_col = np.clip(np.asarray(color_rgb, dtype=np.float32) * (0.50 + 0.55 * ndotl) + 0.08, 0.0, 1.0)

        zb_sub = self.zbuf[ymin:ymax, xmin:xmax]
        vis = z_pix > (zb_sub[mask] - 1.5)
        if not np.any(vis):
            return
        ys_m, xs_m = np.where(mask)
        ys_v, xs_v = ys_m[vis] + ymin, xs_m[vis] + xmin
        self.rgb[ys_v, xs_v] = (1.0 - alpha) * self.rgb[ys_v, xs_v] + alpha * face_col[None, :]

    def finalize(self) -> tuple[np.ndarray, float]:
        out = _downsample_2x(self.rgb) if self.ssaa == 2 else self.rgb
        return np.clip(out, 0.0, 1.0), self.scale / self.ssaa


# ==============================================================================
# 1. CONVENTIONAL CRYSTAL STUDIO RENDERER (VESTA-GRADE)
# ==============================================================================
def render_crystal_studio(
    struct_dict: dict,
    width: int = 420,
    height: int = 300,
    elev: float = 20.0,
    azim: float = -34.0,
    show_polyhedra: bool = True,
    show_axes_triad: bool = True,
) -> tuple[np.ndarray, float]:
    struct = Structure.from_dict(struct_dict)
    try:
        sga = SpacegroupAnalyzer(struct, symprec=0.1)
        conv = sga.get_conventional_standard_structure()
        if len(conv) <= 64:
            struct = conv
    except Exception:
        pass

    if struct.composition.reduced_formula == "Li3N" and len(struct) <= 10:
        struct.make_supercell([2, 2, 1])

    lat = struct.lattice.matrix.copy()
    atom_list = []
    for site in struct:
        el = site.specie.symbol
        f0 = np.mod(site.frac_coords, 1.0)
        for ix in (-1, 0, 1):
            for iy in (-1, 0, 1):
                for iz in (-1, 0, 1):
                    f = f0 + np.array([ix, iy, iz], dtype=float)
                    if np.all((f >= -0.025) & (f <= 1.025)):
                        xyz = f @ lat
                        if not any(np.linalg.norm(xyz - prev[1]) < 0.22 for prev in atom_list):
                            atom_list.append((el, xyz, f))

    # Polyhedral oxyanion ligand completion: complete O ligands around any P, C, B, S(in SO4) inside [0, 1]^3
    oxy_centers = {"P", "C", "B"}
    if any(el in oxy_centers for el, _, _ in atom_list):
        extra_o = []
        o_sites = [s for s in struct if s.specie.symbol == "O"]
        for el_c, xyz_c, f_c in atom_list:
            if el_c not in oxy_centers:
                continue
            for osite in o_sites:
                f_o0 = np.mod(osite.frac_coords, 1.0)
                for ix in (-1, 0, 1):
                    for iy in (-1, 0, 1):
                        for iz in (-1, 0, 1):
                            fo = f_o0 + np.array([ix, iy, iz], dtype=float)
                            xyzo = fo @ lat
                            if 0.88 < np.linalg.norm(xyzo - xyz_c) <= 1.78:
                                if not any(np.linalg.norm(xyzo - p[1]) < 0.22 for p in atom_list + extra_o):
                                    extra_o.append(("O", xyzo, fo))
        atom_list.extend(extra_o)

    center = 0.5 * (lat[0] + lat[1] + lat[2])
    R = rotation_matrix(elev_deg=elev, azim_deg=azim)
    atoms_cam = [(el, (xyz - center) @ R.T, f) for el, xyz, f in atom_list]

    corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=float) @ lat - center
    corners_cam = corners @ R.T
    edges_cam = []
    for a in range(8):
        for b in range(a + 1, 8):
            ba = [(a >> k) & 1 for k in range(3)]
            bb = [(b >> k) & 1 for k in range(3)]
            if sum(abs(x - y) for x, y in zip(ba, bb)) == 1:
                edges_cam.append((corners_cam[a], corners_cam[b]))

    cations = {"Li", "Ag", "Mg", "Al", "Zn", "Sn", "Bi", "Cu"}
    elements_present = {el for el, _, _ in atoms_cam}
    has_oxyanion = bool(elements_present & oxy_centers)
    use_binary_octa = (not has_oxyanion) and ("N" not in elements_present)

    bonds_cam = []
    poly_faces = []
    poly_ridges = []

    for i in range(len(atoms_cam)):
        ei, pi, fi = atoms_cam[i]
        neighbors = []
        for j in range(len(atoms_cam)):
            if i == j:
                continue
            ej, pj, fj = atoms_cam[j]
            d = float(np.linalg.norm(pi - pj))
            if ei in oxy_centers and ej == "O" and 0.88 < d <= 1.80:
                neighbors.append((j, pj))
                if i < j:
                    bonds_cam.append((pi, pj, ei, ej))
            elif has_oxyanion and ei in cations and ej == "O" and 0.90 < d <= 2.28:
                # Subtle cation-oxygen framework bonds
                if i < j:
                    bonds_cam.append((pi, pj, ei, ej))
            elif not has_oxyanion:
                if (ei in cations) != (ej in cations) and 0.90 < d <= 2.86:
                    neighbors.append((j, pj))
                    if i < j:
                        bonds_cam.append((pi, pj, ei, ej))

        if show_polyhedra:
            is_oxy_poly = (ei in oxy_centers and len(neighbors) >= 3)
            is_bin_poly = (
                use_binary_octa and ei in ("Li", "Ag") and 4 <= len(neighbors) <= 6
                and np.all((fi >= 0.12) & (fi <= 0.88))
            )
            if is_oxy_poly or is_bin_poly:
                n_pts = [pj for _, pj in neighbors]
                p_col = to_rgb(ATOM_COLORS.get(ei, "#B9D2E8"))
                r0 = float(np.mean([np.linalg.norm(np_p - pi) for np_p in n_pts]))
                edge_fac = 1.82 if len(n_pts) <= 4 else 1.56
                m_nb = len(n_pts)
                for a in range(m_nb):
                    for b in range(a + 1, m_nb):
                        dab = np.linalg.norm(n_pts[a] - n_pts[b])
                        if dab <= edge_fac * r0:
                            poly_ridges.append((n_pts[a], n_pts[b], p_col))
                            for c in range(b + 1, m_nb):
                                if np.linalg.norm(n_pts[a] - n_pts[c]) <= edge_fac * r0 and np.linalg.norm(n_pts[b] - n_pts[c]) <= edge_fac * r0:
                                    poly_faces.append((n_pts[a], n_pts[b], n_pts[c], p_col))

    pts_arr = np.vstack([corners_cam] + [p[None, :] for _, p, _ in atoms_cam])
    max_r = max(ATOM_RADII.get(el, 0.58) for el, _, _ in atoms_cam)
    span_x = float(pts_arr[:, 0].max() - pts_arr[:, 0].min()) + 2.5 * max_r
    span_y = float(pts_arr[:, 1].max() - pts_arr[:, 1].min()) + 2.9 * max_r
    mid_xy = np.array([
        0.5 * float(pts_arr[:, 0].max() + pts_arr[:, 0].min()),
        0.5 * float(pts_arr[:, 1].max() + pts_arr[:, 1].min()),
        0.0
    ])
    aspect = width / float(height)
    eff_span = max(span_y * 1.14, (span_x / aspect) * 1.15)

    eng = StudioRayEngine(width, height, span_angstrom=eff_span, ssaa=2)
    atoms_shifted = [(el, p - mid_xy) for el, p, _ in atoms_cam]
    radii_arr = np.array([ATOM_RADII.get(el, 0.56) for el, _ in atoms_shifted])
    eng.add_ground_shadow(np.array([p for _, p in atoms_shifted]), radii_arr)

    edge_col = to_rgb("#475569")
    for e1, e2 in edges_cam:
        eng.draw_cylinder(e1 - mid_xy, e2 - mid_xy, radius_A=0.052, color_rgb=edge_col, metallic=0.05)

    for r1, r2, rcol in poly_ridges:
        eng.draw_cylinder(r1 - mid_xy, r2 - mid_xy, radius_A=0.032, color_rgb=rcol, metallic=0.10, alpha=0.65)

    for p1, p2, e1, e2 in bonds_cam:
        pmid = 0.5 * (p1 + p2)
        c1 = to_rgb(ATOM_COLORS.get(e1, "#949DAA"))
        c2 = to_rgb(ATOM_COLORS.get(e2, "#949DAA"))
        brad = 0.085 if (has_oxyanion and (e1 in cations or e2 in cations)) else 0.115
        eng.draw_cylinder(p1 - mid_xy, pmid - mid_xy, radius_A=brad, color_rgb=c1, metallic=0.18)
        eng.draw_cylinder(pmid - mid_xy, p2 - mid_xy, radius_A=brad, color_rgb=c2, metallic=0.18)

    for el, p_sh in atoms_shifted:
        col = to_rgb(ATOM_COLORS.get(el, "#949DAA"))
        met = 0.36 if el in ("Ag", "Li") else 0.14
        eng.draw_sphere(p_sh, ATOM_RADII.get(el, 0.56), col, metallic=met)

    poly_faces.sort(key=lambda f: float(f[0][2] + f[1][2] + f[2][2]))
    for v1, v2, v3, p_col in poly_faces:
        eng.draw_translucent_triangle(v1 - mid_xy, v2 - mid_xy, v3 - mid_xy, p_col, alpha=0.27)

    # 3D crystallographic (a, b, c) mini-triad in bottom-right corner
    if show_axes_triad:
        tri_len = eff_span * 0.115
        orig_cam = np.array([eff_span * aspect * 0.37, -eff_span * 0.35, eff_span * 0.8])
        tri_cols = [to_rgb("#EB6B56"), to_rgb("#2E7A5F"), to_rgb("#2346C8")]
        for k_ax in range(3):
            v_lat = lat[k_ax] / (np.linalg.norm(lat[k_ax]) + 1e-9)
            v_cam = (v_lat @ R.T) * tri_len
            tip = orig_cam + v_cam
            shaft = orig_cam + 0.72 * v_cam
            eng.draw_cylinder(orig_cam, shaft, radius_A=eff_span * 0.0085, color_rgb=tri_cols[k_ax], metallic=0.25)
            eng.draw_cone(shaft, tip, r_base_A=eff_span * 0.020, color_rgb=tri_cols[k_ax], metallic=0.25)
        eng.draw_sphere(orig_cam, eff_span * 0.012, to_rgb("#1C2940"), metallic=0.2)

    return eng.finalize()


# ==============================================================================
# 2. 3D DIRECTIONAL ELASTIC MODULUS SURFACE RENDERER E(n)
# ==============================================================================
def render_modulus_surface_studio(C_6x6: np.ndarray, width: int = 400, height: int = 380, elev: float = 22.0, azim: float = -38.0) -> np.ndarray:
    S = np.linalg.inv(C_6x6)
    n_th, n_ph = 76, 108
    th, ph = np.meshgrid(np.linspace(0.0, np.pi, n_th), np.linspace(0.0, 2.0 * np.pi, n_ph), indexing="ij")
    ux = np.sin(th) * np.cos(ph)
    uy = np.sin(th) * np.sin(ph)
    uz = np.cos(th)
    q = np.stack([ux * ux, uy * uy, uz * uz, uy * uz, ux * uz, ux * uy], axis=-1)
    E_dir = 1.0 / np.einsum("...i,ij,...j->...", q, S, q)
    e_min, e_max = float(E_dir.min()), float(E_dir.max())
    norm_e = (E_dir - e_min) / max(e_max - e_min, 1e-6)

    pts_w = np.stack([ux * E_dir, uy * E_dir, uz * E_dir], axis=-1)
    # Vertex normals via cross-product of tangent vectors
    d_th = np.gradient(pts_w, axis=0)
    d_ph = np.gradient(pts_w, axis=1)
    nrm_w = np.cross(d_th, d_ph)
    nm = np.linalg.norm(nrm_w, axis=-1, keepdims=True)
    # Fix poles where sin(th)=0
    pole_mask = (nm[..., 0] < 1e-5)
    nrm_w[pole_mask] = np.stack([ux, uy, uz], axis=-1)[pole_mask]
    nrm_w /= (np.linalg.norm(nrm_w, axis=-1, keepdims=True) + 1e-8)
    # Ensure outward normal (dot(nrm_w, pts_w) > 0)
    flip = np.sum(nrm_w * pts_w, axis=-1) < 0
    nrm_w[flip] = -nrm_w[flip]

    R = rotation_matrix(elev_deg=elev, azim_deg=azim)
    pts_c = pts_w @ R.T
    nrm_c = nrm_w @ R.T
    cols_v = CMAP_MODULUS(norm_e)[..., :3].astype(np.float32)

    span = e_max * 2.28
    eng = StudioRayEngine(width, height, span_angstrom=span, ssaa=2)
    eng.add_ground_shadow(pts_c.reshape(-1, 3)[::6], np.full((n_th * n_ph) // 6 + 1, 2.0)[:len(pts_c.reshape(-1, 3)[::6])], strength=0.14)

    for i in range(n_th - 1):
        for j in range(n_ph - 1):
            eng.draw_opaque_triangle(
                pts_c[i, j], pts_c[i + 1, j], pts_c[i + 1, j + 1],
                nrm_c[i, j], nrm_c[i + 1, j], nrm_c[i + 1, j + 1],
                cols_v[i, j], cols_v[i + 1, j], cols_v[i + 1, j + 1],
                metallic=0.26,
            )
            eng.draw_opaque_triangle(
                pts_c[i, j], pts_c[i + 1, j + 1], pts_c[i, j + 1],
                nrm_c[i, j], nrm_c[i + 1, j + 1], nrm_c[i, j + 1],
                cols_v[i, j], cols_v[i + 1, j + 1], cols_v[i, j + 1],
                metallic=0.26,
            )

    # Draw [001] soft minimum axis (blue) and [111] stiff diagonal axis (coral, right-upward octant!) protruding cleanly!
    z_vec = (np.array([0.0, 0.0, e_max * 0.92]) @ R.T)
    eng.draw_cylinder(np.zeros(3), z_vec * 0.86, radius_A=e_max * 0.017, color_rgb=to_rgb(ACCENT["lif_dark"]), metallic=0.3)
    eng.draw_cone(z_vec * 0.86, z_vec, r_base_A=e_max * 0.044, color_rgb=to_rgb(ACCENT["lif_dark"]), metallic=0.3)

    d111 = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    v111 = (d111 * (e_max * 1.26)) @ R.T
    eng.draw_cylinder(np.zeros(3), v111 * 0.88, radius_A=e_max * 0.019, color_rgb=to_rgb(ACCENT["coral_alert"]), metallic=0.35)
    eng.draw_cone(v111 * 0.88, v111, r_base_A=e_max * 0.048, color_rgb=to_rgb(ACCENT["coral_alert"]), metallic=0.35)

    rgb, _ = eng.finalize()
    return rgb


# ==============================================================================
# 3. 3D VOXEL COMPOSITE & ION-FLUX STREAMLINE STUDIO RENDERER
# ==============================================================================
def render_voxel_composite_studio(
    mask_beta_xyz: np.ndarray,
    mask_sheath_xyz: np.ndarray = None,
    show_outer_layer: bool = False,
    cutaway_front: bool = False,
    streamlines_xyz: list[tuple[np.ndarray, str]] = None,
    clean_isolated_specks: bool = True,
    width: int = 360,
    height: int = 360,
    elev: float = 23.0,
    azim: float = -52.0,
) -> np.ndarray:
    N = mask_beta_xyz.shape[0]
    beta_clean = mask_beta_xyz.astype(bool).copy()
    if clean_isolated_specks:
        lbl_arr, n_cc = nd_label(beta_clean)
        if n_cc > 0:
            sizes = np.bincount(lbl_arr.ravel())
            keep = sizes >= 16
            keep[0] = False
            beta_clean = keep[lbl_arr]

    Nz_out = (N // 4) if show_outer_layer else 0
    Nz_li = max(6, N // 9)
    Nz_tot = Nz_li + N + Nz_out

    vol = np.zeros((N, N, Nz_tot), dtype=np.uint8)
    vol[:, :, :Nz_li] = 1
    inner_slice = slice(Nz_li, Nz_li + N)
    if mask_sheath_xyz is not None:
        vol[:, :, inner_slice][mask_sheath_xyz > 0] = 4
    vol[:, :, inner_slice][beta_clean] = 3

    if show_outer_layer:
        vol[:, :, Nz_li + N:] = 5
        if cutaway_front:
            vol[:, :N // 2, Nz_li + N:] = 0
            vol[:, :N // 3, inner_slice] = 0

    ssaa = 2
    W, H = width * ssaa, height * ssaa
    R = rotation_matrix(elev_deg=elev, azim_deg=azim)
    right, up, view_dir = R[0], R[1], R[2]

    center = np.array([N * 0.5, N * 0.5, Nz_tot * 0.48], dtype=np.float32)
    box_corners = np.array([[i * N, j * N, k * Nz_tot] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=np.float32) - center
    proj_x = box_corners @ right
    proj_y = box_corners @ up
    proj_d = box_corners @ view_dir
    span = max(float(proj_x.max() - proj_x.min()), float(proj_y.max() - proj_y.min())) * 1.13
    px_scale = min(W, H) / span

    # Pad OpaqueMask by 3 voxels of air on ALL 6 outer boundaries so outer slab faces have bright true outward normals!
    pad_w = 3
    OpaqueMask = (vol == 1) | (vol == 3) | (vol == 4)
    padded_occ = np.pad(OpaqueMask.astype(np.float32), pad_w, mode="constant", constant_values=0.0)
    smooth_pad = gaussian_filter(padded_occ, sigma=0.85)
    gx_p, gy_p, gz_p = np.gradient(-smooth_pad)
    gx = gx_p[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]
    gy = gy_p[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]
    gz = gz_p[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]
    smooth_occ = smooth_pad[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]

    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    sx = (xx - W * 0.5) / px_scale
    sy = (H * 0.515 - yy) / px_scale

    d_min, d_max = float(proj_d.min()) - 2.0, float(proj_d.max()) + 2.0
    p_base = center[None, None, :] + sx[:, :, None] * right[None, None, :] + sy[:, :, None] * up[None, None, :]

    bmin = np.array([0.0, 0.0, 0.0], dtype=np.float32)
    bmax = np.array([float(N - 0.001), float(N - 0.001), float(Nz_tot - 0.001)], dtype=np.float32)
    t_near = np.full((H, W), d_min, dtype=np.float32)
    t_far = np.full((H, W), d_max, dtype=np.float32)
    ray_hit_box = np.ones((H, W), dtype=bool)
    for ax_i in range(3):
        vd = float(view_dir[ax_i])
        pb = p_base[:, :, ax_i]
        if abs(vd) < 1e-6:
            ray_hit_box &= (pb >= bmin[ax_i]) & (pb <= bmax[ax_i])
        else:
            t1 = (bmin[ax_i] - pb) / vd
            t2 = (bmax[ax_i] - pb) / vd
            t_near = np.maximum(t_near, np.minimum(t1, t2))
            t_far = np.minimum(t_far, np.maximum(t1, t2))
    ray_hit_box &= (t_far >= t_near)

    img = np.ones((H, W, 3), dtype=np.float32)
    zbuf = np.full((H, W), -1e9, dtype=np.float32)

    hy_idx, hx_idx = np.where(ray_hit_box)
    if len(hy_idx) > 0:
        pb_hit = p_base[hy_idx, hx_idx]
        d_start = t_far[hy_idx, hx_idx]
        d_end = t_near[hy_idx, hx_idx]
        n_steps = int(max(N, Nz_tot) * 2.3)

        hit_found = np.zeros(len(hy_idx), dtype=bool)
        hit_phase = np.zeros(len(hy_idx), dtype=np.uint8)
        hit_pos = np.zeros((len(hy_idx), 3), dtype=np.float32)
        hit_d = np.full(len(hy_idx), -1e9, dtype=np.float32)
        outer_tint = np.zeros(len(hy_idx), dtype=bool)
        lif_path = np.zeros(len(hy_idx), dtype=np.float32)

        step_size = (d_max - d_min) / float(n_steps)
        for s_i in range(n_steps + 1):
            active = ~hit_found
            if not np.any(active):
                break
            d_cur = d_start[active] - s_i * step_size
            in_slab = d_cur >= d_end[active]
            if not np.any(in_slab):
                continue
            act_ids = np.where(active)[0][in_slab]
            dc = d_cur[in_slab]
            pts = pb_hit[act_ids] + dc[:, None] * view_dir[None, :]
            ix = np.clip(pts[:, 0].astype(np.int32), 0, N - 1)
            iy = np.clip(pts[:, 1].astype(np.int32), 0, N - 1)
            iz = np.clip(pts[:, 2].astype(np.int32), 0, Nz_tot - 1)
            ph = vol[ix, iy, iz]

            outer_tint[act_ids[ph == 5]] = True
            in_inner_lif = (ph == 0) & (iz >= Nz_li) & (iz < Nz_li + N)
            if not cutaway_front:
                lif_path[act_ids[in_inner_lif]] += step_size / float(N)
            else:
                lif_path[act_ids[in_inner_lif & (iy >= N // 3)]] += step_size / float(N)

            is_op = (ph == 1) | (ph == 3) | (ph == 4)
            if np.any(is_op):
                op_ids = act_ids[is_op]
                hit_found[op_ids] = True
                hit_phase[op_ids] = ph[is_op]
                # Sample gradient 0.35 step toward viewer so surface normal is razor-sharp!
                hit_pos[op_ids] = pts[is_op] + 0.35 * step_size * view_dir[None, :]
                hit_d[op_ids] = dc[is_op]

        op_mask = hit_found
        if np.any(op_mask):
            hp = hit_pos[op_mask]
            ix = np.clip(hp[:, 0].astype(np.int32), 0, N - 1)
            iy = np.clip(hp[:, 1].astype(np.int32), 0, N - 1)
            iz = np.clip(hp[:, 2].astype(np.int32), 0, Nz_tot - 1)
            nx, ny, nz = gx[ix, iy, iz], gy[ix, iy, iz], gz[ix, iy, iz]
            nm = np.sqrt(nx * nx + ny * ny + nz * nz) + 1e-8
            n_world = np.stack([nx / nm, ny / nm, nz / nm], axis=-1)

            n_cam = n_world @ R.T
            key = np.array([-0.45, 0.62, 0.64], dtype=np.float32)
            key /= np.linalg.norm(key)
            fill = np.array([0.62, -0.22, 0.75], dtype=np.float32)
            fill /= np.linalg.norm(fill)

            ndotl = np.maximum(0.0, n_cam @ key)
            ndotf = np.maximum(0.0, n_cam @ fill)
            h_vec = key + np.array([0.0, 0.0, 1.0], dtype=np.float32)
            h_vec /= np.linalg.norm(h_vec)
            spec = np.maximum(0.0, n_cam @ h_vec) ** 26.0

            ao_pt = np.clip(hp + 2.2 * n_world, [0, 0, 0], [N - 1.01, N - 1.01, Nz_tot - 1.01]).astype(np.int32)
            ao = 1.0 - 0.34 * smooth_occ[ao_pt[:, 0], ao_pt[:, 1], ao_pt[:, 2]]

            c_map = {
                1: np.array(to_rgb(COMPOSITE_COLORS["li_metal"]), dtype=np.float32),
                3: np.array(to_rgb(COMPOSITE_COLORS["beta_li3n"]), dtype=np.float32),
                4: np.array(to_rgb(COMPOSITE_COLORS["protective"]), dtype=np.float32),
            }
            base_c = np.zeros((np.sum(op_mask), 3), dtype=np.float32)
            h_ph = hit_phase[op_mask]
            for k_ph, rgb_ph in c_map.items():
                base_c[h_ph == k_ph] = rgb_ph

            shaded = base_c * ((0.38 + 0.58 * ndotl + 0.18 * ndotf) * ao)[:, None] + (0.26 * spec * ao)[:, None]
            shaded = np.clip(shaded, 0.0, 1.0)

            oy, ox = hy_idx[op_mask], hx_idx[op_mask]
            img[oy, ox] = shaded
            zbuf[oy, ox] = hit_d[op_mask] * px_scale

        lif_col = np.array(to_rgb(COMPOSITE_COLORS["lif_matrix"]), dtype=np.float32)
        has_lif = lif_path > 0.01
        if np.any(has_lif):
            al = np.clip(0.14 + 0.22 * lif_path[has_lif], 0.0, 0.34)[:, None]
            ly, lx = hy_idx[has_lif], hx_idx[has_lif]
            img[ly, lx] = (1.0 - al) * img[ly, lx] + al * lif_col[None, :]

        out_col = np.array(to_rgb(COMPOSITE_COLORS["organic_outer"]), dtype=np.float32)
        if np.any(outer_tint):
            ty, tx = hy_idx[outer_tint], hx_idx[outer_tint]
            img[ty, tx] = 0.65 * img[ty, tx] + 0.35 * out_col[None, :]

    eng = StudioRayEngine(width, height, span_angstrom=span, ssaa=ssaa)
    eng.rgb = img
    eng.zbuf = zbuf
    eng.add_ground_shadow(box_corners @ R.T, np.full(8, 1.5), strength=0.11)

    wire_c = to_rgb("#5A7E9F")
    z_bot, z_top = float(Nz_li), float(Nz_li + N)
    c8 = np.array([[i * N, j * N, zk] for i in (0, 1) for j in (0, 1) for zk in (z_bot, z_top)], dtype=np.float32) - center
    c8_cam = c8 @ R.T
    for a in range(8):
        for b in range(a + 1, 8):
            ba = [(a >> k) & 1 for k in range(3)]
            bb = [(b >> k) & 1 for k in range(3)]
            if sum(abs(x - y) for x, y in zip(ba, bb)) == 1:
                eng.draw_cylinder(c8_cam[a], c8_cam[b], radius_A=0.28, color_rgb=wire_c, metallic=0.1)

    if show_outer_layer:
        z_ot = float(Nz_tot)
        co8 = np.array([[i * N, j * N, zk] for i in (0, 1) for j in (0, 1) for zk in (z_top, z_ot)], dtype=np.float32) - center
        co8_cam = co8 @ R.T
        out_wire = to_rgb(ACCENT["outer_dark"])
        for a in range(8):
            for b in range(a + 1, 8):
                ba = [(a >> k) & 1 for k in range(3)]
                bb = [(b >> k) & 1 for k in range(3)]
                if sum(abs(x - y) for x, y in zip(ba, bb)) == 1:
                    eng.draw_cylinder(co8_cam[a], co8_cam[b], radius_A=0.26, color_rgb=out_wire, metallic=0.1)

    if streamlines_xyz:
        for tr_xyz, hex_c in streamlines_xyz:
            col_s = to_rgb(hex_c)
            pts_w = gaussian_filter(tr_xyz.astype(np.float32), sigma=(1.1, 0.0))
            pts_w[:, 2] += float(Nz_li)
            pts_c = (pts_w - center[None, :]) @ R.T
            for k in range(len(pts_c) - 1):
                eng.draw_cylinder(pts_c[k], pts_c[k + 1], radius_A=0.38, color_rgb=col_s, metallic=0.35)
                eng.draw_sphere(pts_c[k], radius_A=0.38, color_rgb=col_s, metallic=0.35)
            if len(pts_c) >= 6:
                mid_i = len(pts_c) // 2
                eng.draw_cone(pts_c[mid_i - 1], pts_c[mid_i + 1], r_base_A=0.88, color_rgb=col_s, metallic=0.38)

    rgb_final, _ = eng.finalize()
    return rgb_final


# ==============================================================================
# 4. 3D MD PERIODIC BOX & SOLVATION SHELL RENDERER
# ==============================================================================
def render_md_cluster_studio(pdb_path: Path, width: int = 360, height: int = 320, span_A: float = 11.8) -> tuple[np.ndarray, float]:
    atoms = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            el = ln[76:78].strip()
            if not el:
                tok = ln[12:16].strip()
                el = "".join(c for c in tok if c.isalpha())[:2].capitalize()
            atoms.append((el, np.array([x, y, z], dtype=float)))

    ctr = np.mean([p for _, p in atoms], axis=0)
    R = rotation_matrix(elev_deg=18.0, azim_deg=-32.0)
    atoms_c = [(e, (p - ctr) @ R.T) for e, p in atoms]

    eng = StudioRayEngine(width, height, span_angstrom=span_A, ssaa=2)
    eng.add_ground_shadow(np.array([p for _, p in atoms_c]), np.array([ATOM_RADII.get(e, 0.5) for e, _ in atoms_c]), strength=0.13)

    # Covalent bonds & Li+ first-shell coordination rays
    for i in range(len(atoms_c)):
        ei, pi = atoms_c[i]
        for j in range(i + 1, len(atoms_c)):
            ej, pj = atoms_c[j]
            d = float(np.linalg.norm(pi - pj))
            if "Li" in (ei, ej):
                other = ej if ei == "Li" else ei
                if other in ("O", "F", "N") and 1.65 <= d <= 2.55:
                    # Dashed golden/purple coordination vector
                    for s_k in range(0, 5, 2):
                        q1 = pi + (s_k / 5.0) * (pj - pi)
                        q2 = pi + ((s_k + 1.1) / 5.0) * (pj - pi)
                        eng.draw_cylinder(q1, q2, radius_A=0.055, color_rgb=to_rgb(ATOM_COLORS["Li"]), metallic=0.3)
                continue
            cut = 1.24 if "H" in (ei, ej) else 1.82
            if 0.65 < d <= cut:
                pm = 0.5 * (pi + pj)
                eng.draw_cylinder(pi, pm, radius_A=0.105, color_rgb=to_rgb(ATOM_COLORS.get(ei, "#949DAA")), metallic=0.18)
                eng.draw_cylinder(pm, pj, radius_A=0.105, color_rgb=to_rgb(ATOM_COLORS.get(ej, "#949DAA")), metallic=0.18)

    for el, pc in atoms_c:
        rad = 0.72 if el == "Li" else ATOM_RADII.get(el, 0.48) * 0.88
        eng.draw_sphere(pc, rad, to_rgb(ATOM_COLORS.get(el, "#949DAA")), metallic=0.32 if el == "Li" else 0.14)

    return eng.finalize()


def render_md_periodic_box_studio(xyz_path: Path, width: int = 380, height: int = 340) -> tuple[np.ndarray, float]:
    """Render 2,340-atom periodic LiFSI/DME MD box with translucent DME background and highlighted Li+-FSI- AGG chains."""
    lines = xyz_path.read_text(encoding="utf-8").splitlines()
    n_at = int(lines[0].strip())
    atoms = []
    for ln in lines[2:2 + n_at]:
        sp = ln.split()
        if len(sp) >= 4:
            atoms.append((sp[0], np.array([float(sp[1]), float(sp[2]), float(sp[3])], dtype=float)))

    pts = np.array([p for _, p in atoms])
    bmin, bmax = pts.min(axis=0), pts.max(axis=0)
    L_box = float(np.max(bmax - bmin))
    ctr = 0.5 * (bmin + bmax)
    R = rotation_matrix(elev_deg=21.0, azim_deg=-38.0)

    # Identify FSI- atoms (S, N, F, and O bonded to S within 1.65 A) vs DME solvent (C, H, ether O)
    els = [a[0] for a in atoms]
    s_pts = pts[[i for i, e in enumerate(els) if e == "S"]]
    is_anion_or_li = np.zeros(len(atoms), dtype=bool)
    for idx, (e, p) in enumerate(atoms):
        if e in ("Li", "S", "N", "F"):
            is_anion_or_li[idx] = True
        elif e == "O" and len(s_pts) > 0 and np.min(np.linalg.norm(s_pts - p, axis=1)) <= 1.70:
            is_anion_or_li[idx] = True

    span = L_box * 1.56
    eng = StudioRayEngine(width, height, span_angstrom=span, ssaa=2)
    c8 = (np.array([[i, j, k] for i in (-0.5, 0.5) for j in (-0.5, 0.5) for k in (-0.5, 0.5)]) * L_box) @ R.T
    eng.add_ground_shadow(c8, np.full(8, 0.8), strength=0.13)

    # Soft translucent solvent haze spheres (subsampled C/O of DME so box depth feels rich & uncluttered)
    pts_c = (pts - ctr[None, :]) @ R.T
    for idx in range(0, len(atoms), 2):
        if not is_anion_or_li[idx] and els[idx] in ("C", "O"):
            eng.draw_sphere(pts_c[idx], 0.36, to_rgb("#CBD5E1" if els[idx] == "C" else "#F4B8AE"), metallic=0.05, alpha=0.26)

    # Highlighted Li+ and FSI- ions & bonds inside periodic box
    fg_ids = np.where(is_anion_or_li)[0]
    for ii in range(len(fg_ids)):
        i = fg_ids[ii]
        ei, pi = els[i], pts_c[i]
        if ei == "Li":
            continue
        for jj in range(ii + 1, len(fg_ids)):
            j = fg_ids[jj]
            ej, pj = els[j], pts_c[j]
            if ej == "Li":
                continue
            d = float(np.linalg.norm(pi - pj))
            if 0.9 < d <= 1.80:
                pm = 0.5 * (pi + pj)
                eng.draw_cylinder(pi, pm, 0.11, to_rgb(ATOM_COLORS[ei]), metallic=0.18)
                eng.draw_cylinder(pm, pj, 0.11, to_rgb(ATOM_COLORS[ej]), metallic=0.18)

    for i in fg_ids:
        e = els[i]
        rad = 0.68 if e == "Li" else ATOM_RADII.get(e, 0.48) * 0.78
        eng.draw_sphere(pts_c[i], rad, to_rgb(ATOM_COLORS.get(e, "#949DAA")), metallic=0.35 if e == "Li" else 0.16)

    # Periodic simulation box edges
    box_c = to_rgb("#334155")
    for a in range(8):
        for b in range(a + 1, 8):
            ba = [(a >> k) & 1 for k in range(3)]
            bb = [(b >> k) & 1 for k in range(3)]
            if sum(abs(x - y) for x, y in zip(ba, bb)) == 1:
                eng.draw_cylinder(c8[a], c8[b], radius_A=0.14, color_rgb=box_c, metallic=0.1)

    return eng.finalize()


# ==============================================================================
# 5. 3D ISOMETRIC LAYERED SEI ARCHITECTURE & SYNTHESIS STAGE RENDERER
# ==============================================================================
def render_sei_stage_block_studio(
    mode: str,
    width: int = 380,
    height: int = 290,
    elev: float = 22.0,
    azim: float = -48.0,
) -> np.ndarray:
    """
    Render 3D shaded cutaway SEI architectural state on a 56x56xNz grid:
      mode in {
        'xsei_blueprint': Full bilayer XSEI (Li0 + LiF + 3x3 dual-flared beta-Li3N + wet outer + Li+ ions above),
        'step1_nitride':  Clean Li0 + anchored dual-flared beta-Li3N scaffold,
        'step2_infill':   Step 1 + [111]-textured LiF lateral infill leaving crowns open,
        'step3_full':     Complete staged SEI1 with compliant 20 nm organic top seal,
        'control_dense':  Scaffold-free dense LiF + organic top seal (zero beta-Li3N channels),
        'spontaneous':    Inhomogeneous mosaic SEI with Li2O chunks, cracked LiF, and incipient Li0 dendrite!
      }
    """
    N = 52
    Nz_li = 9
    Nz_in = 32
    Nz_out = 9 if mode in ("xsei_blueprint", "step3_full", "control_dense", "spontaneous") else 0
    Nz_tot = Nz_li + Nz_in + Nz_out + 6

    # Phase codes: 0=air, 1=Li0, 2=LiF(opaque back/sides), 3=beta-Li3N, 4=Li2O/byproduct(coral), 5=wet_outer
    vol = np.zeros((N, N, Nz_tot), dtype=np.uint8)
    vol[:, :, :Nz_li] = 1

    z_grid, y_grid, x_grid = np.indices((Nz_in, N, N), dtype=np.float32)
    zn = (z_grid + 0.5) / Nz_in
    yn = (y_grid + 0.5) / N
    xn = (x_grid + 0.5) / N

    # 3x3 dual-flared hourglass channels
    gx_m = np.minimum(np.abs((xn * 3.0) % 1.0 - 0.5), 0.5)
    gy_m = np.minimum(np.abs((yn * 3.0) % 1.0 - 0.5), 0.5)
    d2 = gx_m ** 2 + gy_m ** 2
    flare = 1.0 + 1.05 * np.clip((zn - 0.66) / 0.34, 0, 1) + 0.85 * np.clip((0.28 - zn) / 0.28, 0, 1)
    hg_zyx = (d2 / (flare ** 2)) <= 0.036
    hg_xyz = np.transpose(hg_zyx, (2, 1, 0))

    in_sl = slice(Nz_li, Nz_li + Nz_in)

    if mode == "step1_nitride":
        vol[:, :, in_sl][hg_xyz] = 3
    elif mode in ("step2_infill", "step3_full", "xsei_blueprint"):
        vol[:, :, in_sl] = 2
        vol[:, :, in_sl][hg_xyz] = 3
        # Front cutaway wedge so interior channels & LiF matrix both display in 3D relief!
        vol[:N // 2, :N // 2, in_sl] = np.where(hg_xyz[:N // 2, :N // 2, :], 3, 0)
        if Nz_out > 0:
            vol[:, :, Nz_li + Nz_in : Nz_li + Nz_in + Nz_out] = 5
            vol[:N // 2, :N // 3, Nz_li + Nz_in : Nz_li + Nz_in + Nz_out] = 0
    elif mode == "control_dense":
        vol[:, :, in_sl] = 2
        vol[:N // 3, :N // 3, in_sl] = 0
        vol[:, :, Nz_li + Nz_in : Nz_li + Nz_in + Nz_out] = 5
        vol[:N // 3, :N // 3, Nz_li + Nz_in : Nz_li + Nz_in + Nz_out] = 0
    elif mode == "spontaneous":
        rng = np.random.default_rng(42)
        # Rough uneven film + random Li2O inclusions + central V-crack & Li0 dendrite protrusion!
        vol[:, :, in_sl] = 2
        for _ in range(14):
            cx, cy, cz = rng.integers(6, N - 6), rng.integers(6, N - 6), rng.integers(Nz_li + 3, Nz_li + Nz_in - 3)
            rr = rng.integers(5, 9)
            xx_b, yy_b, zz_b = np.ogrid[:N, :N, :Nz_tot]
            sph = (xx_b - cx) ** 2 + (yy_b - cy) ** 2 + (zz_b - cz) ** 2 <= rr ** 2
            vol[sph & (zz_b >= Nz_li) & (zz_b < Nz_li + Nz_in)] = 4
        # Prominent Li0 dendrite spear shooting up right through the front cutaway mosaic crack!
        xx_d, yy_d, zz_d = np.ogrid[:N, :N, :Nz_tot]
        r_cone = np.maximum(0.0, 10.5 * (1.0 - (zz_d - Nz_li) / float(Nz_in + 9)))
        dend = ((xx_d - N * 0.34) ** 2 + (yy_d - N * 0.34) ** 2 <= r_cone ** 2) & (zz_d >= Nz_li) & (zz_d < Nz_li + Nz_in + 9)
        vol[dend] = 1
        crack = ((xx_d - N * 0.34) ** 2 + (yy_d - N * 0.34) ** 2 <= (r_cone + 3.5) ** 2) & (~dend) & (zz_d >= Nz_li + 8)
        vol[crack] = 0
        vol[:N // 2, :N // 2, in_sl] = np.where(vol[:N // 2, :N // 2, in_sl] == 2, 0, vol[:N // 2, :N // 2, in_sl])

    ssaa = 2
    W, H = width * ssaa, height * ssaa
    R = rotation_matrix(elev_deg=elev, azim_deg=azim)
    right, up, view_dir = R[0], R[1], R[2]

    center = np.array([N * 0.5, N * 0.5, (Nz_li + Nz_in + Nz_out) * 0.48], dtype=np.float32)
    box_corners = np.array([[i * N, j * N, k * (Nz_li + Nz_in + max(Nz_out, 2))] for i in (0, 1) for j in (0, 1) for k in (0, 1)], dtype=np.float32) - center
    proj_x, proj_y, proj_d = box_corners @ right, box_corners @ up, box_corners @ view_dir
    span = max(float(proj_x.max() - proj_x.min()), float(proj_y.max() - proj_y.min()) * (width / float(height))) * 1.12
    px_scale = min(W, H * (width / float(height))) / span

    pad_w = 3
    OpaqueMask = (vol == 1) | (vol == 2) | (vol == 3) | (vol == 4)
    padded_occ = np.pad(OpaqueMask.astype(np.float32), pad_w, mode="constant", constant_values=0.0)
    smooth_pad = gaussian_filter(padded_occ, sigma=0.8)
    gx_p, gy_p, gz_p = np.gradient(-smooth_pad)
    gx = gx_p[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]
    gy = gy_p[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]
    gz = gz_p[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]
    smooth_occ = smooth_pad[pad_w:-pad_w, pad_w:-pad_w, pad_w:-pad_w]

    yy, xx = np.mgrid[0:H, 0:W].astype(np.float32)
    sx = (xx - W * 0.5) / px_scale
    sy = (H * 0.52 - yy) / px_scale
    d_min, d_max = float(proj_d.min()) - 4.0, float(proj_d.max()) + 4.0
    p_base = center[None, None, :] + sx[:, :, None] * right[None, None, :] + sy[:, :, None] * up[None, None, :]

    bmin = np.array([0.0, 0.0, 0.0], dtype=np.float32)
    bmax = np.array([float(N - 0.001), float(N - 0.001), float(Nz_tot - 0.001)], dtype=np.float32)
    t_near = np.full((H, W), d_min, dtype=np.float32)
    t_far = np.full((H, W), d_max, dtype=np.float32)
    ray_hit_box = np.ones((H, W), dtype=bool)
    for ax_i in range(3):
        vd = float(view_dir[ax_i])
        pb = p_base[:, :, ax_i]
        if abs(vd) < 1e-6:
            ray_hit_box &= (pb >= bmin[ax_i]) & (pb <= bmax[ax_i])
        else:
            t1, t2 = (bmin[ax_i] - pb) / vd, (bmax[ax_i] - pb) / vd
            t_near = np.maximum(t_near, np.minimum(t1, t2))
            t_far = np.minimum(t_far, np.maximum(t1, t2))
    ray_hit_box &= (t_far >= t_near)

    img = np.ones((H, W, 3), dtype=np.float32)
    zbuf = np.full((H, W), -1e9, dtype=np.float32)
    hy_idx, hx_idx = np.where(ray_hit_box)

    if len(hy_idx) > 0:
        pb_hit = p_base[hy_idx, hx_idx]
        d_start, d_end = t_far[hy_idx, hx_idx], t_near[hy_idx, hx_idx]
        n_steps = int(max(N, Nz_tot) * 2.2)
        step_size = (d_max - d_min) / float(n_steps)

        hit_found = np.zeros(len(hy_idx), dtype=bool)
        hit_phase = np.zeros(len(hy_idx), dtype=np.uint8)
        hit_pos = np.zeros((len(hy_idx), 3), dtype=np.float32)
        hit_d = np.full(len(hy_idx), -1e9, dtype=np.float32)
        outer_tint = np.zeros(len(hy_idx), dtype=bool)

        for s_i in range(n_steps + 1):
            active = ~hit_found
            if not np.any(active):
                break
            d_cur = d_start[active] - s_i * step_size
            in_slab = d_cur >= d_end[active]
            if not np.any(in_slab):
                continue
            act_ids = np.where(active)[0][in_slab]
            dc = d_cur[in_slab]
            pts = pb_hit[act_ids] + dc[:, None] * view_dir[None, :]
            ix = np.clip(pts[:, 0].astype(np.int32), 0, N - 1)
            iy = np.clip(pts[:, 1].astype(np.int32), 0, N - 1)
            iz = np.clip(pts[:, 2].astype(np.int32), 0, Nz_tot - 1)
            ph = vol[ix, iy, iz]

            outer_tint[act_ids[ph == 5]] = True
            is_op = (ph >= 1) & (ph <= 4)
            if np.any(is_op):
                op_ids = act_ids[is_op]
                hit_found[op_ids] = True
                hit_phase[op_ids] = ph[is_op]
                hit_pos[op_ids] = pts[is_op] + 0.35 * step_size * view_dir[None, :]
                hit_d[op_ids] = dc[is_op]

        if np.any(hit_found):
            hp = hit_pos[hit_found]
            ix = np.clip(hp[:, 0].astype(np.int32), 0, N - 1)
            iy = np.clip(hp[:, 1].astype(np.int32), 0, N - 1)
            iz = np.clip(hp[:, 2].astype(np.int32), 0, Nz_tot - 1)
            nx, ny, nz = gx[ix, iy, iz], gy[ix, iy, iz], gz[ix, iy, iz]
            nm = np.sqrt(nx * nx + ny * ny + nz * nz) + 1e-8
            n_world = np.stack([nx / nm, ny / nm, nz / nm], axis=-1)
            n_cam = n_world @ R.T

            key = np.array([-0.45, 0.62, 0.64], dtype=np.float32)
            key /= np.linalg.norm(key)
            fill = np.array([0.62, -0.22, 0.75], dtype=np.float32)
            fill /= np.linalg.norm(fill)
            ndotl = np.maximum(0.0, n_cam @ key)
            ndotf = np.maximum(0.0, n_cam @ fill)
            h_vec = (key + np.array([0.0, 0.0, 1.0], dtype=np.float32))
            h_vec /= np.linalg.norm(h_vec)
            spec = np.maximum(0.0, n_cam @ h_vec) ** 28.0

            ao_pt = np.clip(hp + 2.0 * n_world, [0, 0, 0], [N - 1.01, N - 1.01, Nz_tot - 1.01]).astype(np.int32)
            ao = 1.0 - 0.32 * smooth_occ[ao_pt[:, 0], ao_pt[:, 1], ao_pt[:, 2]]

            c_map = {
                1: np.array(to_rgb(COMPOSITE_COLORS["li_metal"]), dtype=np.float32),
                2: np.array(to_rgb(COMPOSITE_COLORS["lif_matrix"]), dtype=np.float32),
                3: np.array(to_rgb(COMPOSITE_COLORS["beta_li3n"]), dtype=np.float32),
                4: np.array(to_rgb(ATOM_COLORS["O"]), dtype=np.float32),
            }
            base_c = np.zeros((np.sum(hit_found), 3), dtype=np.float32)
            h_ph = hit_phase[hit_found]
            for k_ph, rgb_ph in c_map.items():
                base_c[h_ph == k_ph] = rgb_ph

            shaded = np.clip(base_c * ((0.44 + 0.52 * ndotl + 0.28 * ndotf) * ao)[:, None] + (0.24 * spec * ao)[:, None], 0.0, 1.0)
            oy, ox = hy_idx[hit_found], hx_idx[hit_found]
            img[oy, ox] = shaded
            zbuf[oy, ox] = hit_d[hit_found] * px_scale

        if np.any(outer_tint):
            out_col = np.array(to_rgb(COMPOSITE_COLORS["organic_outer"]), dtype=np.float32)
            ty, tx = hy_idx[outer_tint], hx_idx[outer_tint]
            img[ty, tx] = 0.54 * img[ty, tx] + 0.46 * out_col[None, :]

    eng = StudioRayEngine(width, height, span_angstrom=(W / px_scale), ssaa=ssaa)
    eng.rgb = img
    eng.zbuf = zbuf
    eng.cy = H * 0.52
    eng.add_ground_shadow(box_corners @ R.T, np.full(8, 1.2), strength=0.11)

    # Floating solvated Li+ spheres descending above XSEI blueprint or SEI1
    if mode in ("xsei_blueprint", "step3_full"):
        for ix_f, iy_f in [(0.20, 0.20), (0.50, 0.50), (0.80, 0.20), (0.20, 0.80), (0.80, 0.80)]:
            p_li = (np.array([N * ix_f, N * iy_f, float(Nz_li + Nz_in + Nz_out + 3.2)]) - center) @ R.T
            eng.draw_sphere(p_li, radius_A=1.85, color_rgb=to_rgb(ATOM_COLORS["Li"]), metallic=0.35)

    rgb_out, _ = eng.finalize()
    return rgb_out
