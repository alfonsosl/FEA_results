"""Datos de ejemplo sintéticos basados en soluciones analíticas.

Sirven para probar la herramienta, para los tests y como demostración en la
app. **No son resultados MEF reales**: se generan con soluciones cerradas
(Kirsch, Lamé) y se les añaden deliberadamente efectos típicos de un modelo
MEF (singularidad en un apoyo, error de discretización) para que el motor de
conclusiones tenga algo que detectar.

* :func:`plate_with_hole` — placa con agujero circular a tracción (Kirsch, Kt = 3).
* :func:`thick_cylinder_path` — SCL radial de un cilindro de pared gruesa (Lamé).
* :func:`nonlinear_steps` — análisis multipaso con pérdida de rigidez.
* :func:`optistruct_cantilever` — conjunto ``.fem/.disp/.strs/.spcf/.out`` de
  OptiStruct para una viga en voladizo (Euler-Bernoulli).
* :func:`write_all` — escribe todos los ficheros de ejemplo en una carpeta,
  incluidos ``.rpt`` (Abaqus) y ``.frd`` (CalculiX) sintéticos.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def kirsch(x: np.ndarray, y: np.ndarray, sigma: float, a: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tensiones (σxx, σyy, τxy) de Kirsch: placa infinita con agujero de radio a, tracción σ en x."""
    r = np.hypot(x, y)
    th = np.arctan2(y, x)
    ar2, ar4 = (a / r) ** 2, (a / r) ** 4
    c2, s2 = np.cos(2 * th), np.sin(2 * th)
    srr = sigma / 2 * (1 - ar2) + sigma / 2 * (1 - 4 * ar2 + 3 * ar4) * c2
    stt = sigma / 2 * (1 + ar2) - sigma / 2 * (1 + 3 * ar4) * c2
    srt = -sigma / 2 * (1 + 2 * ar2 - 3 * ar4) * s2
    c, s = np.cos(th), np.sin(th)
    sxx = srr * c**2 + stt * s**2 - 2 * srt * s * c
    syy = srr * s**2 + stt * c**2 + 2 * srt * s * c
    sxy = (srr - stt) * s * c + srt * (c**2 - s**2)
    return sxx, syy, sxy


def plate_with_hole(
    h: float = 2.0,
    sigma: float = 100.0,
    a: float = 10.0,
    L: float = 100.0,
    thickness: float = 5.0,
    E: float = 210000.0,
    nu: float = 0.3,
    singularity: float = 2.5,
    discretization_error: float = 0.0,
) -> pd.DataFrame:
    """Placa 2L × 2L con agujero central de radio ``a`` (tensión plana).

    Parameters
    ----------
    h:
        Tamaño de "malla" (separación entre nodos) [mm].
    singularity:
        Factor por el que se multiplica la tensión en la esquina del apoyo
        (x = −L, y = −L). 1 = sin singularidad.
    discretization_error:
        Error relativo que se resta al campo, escalado con (h/a)². Simula que
        una malla gruesa subestima el pico.
    """
    # Anillos finos alrededor del agujero + rejilla exterior.
    rings = np.arange(a, 3 * a, h / 2)
    pts = []
    for r in rings:
        n = 4 * max(4, int(np.ceil(2 * np.pi * r / (h / 2) / 4)))  # múltiplo de 4: nodos en 0°, 90°…
        th = np.linspace(0, 2 * np.pi, n, endpoint=False)
        pts.append(np.column_stack([r * np.cos(th), r * np.sin(th)]))
    g = np.arange(-L, L + 1e-9, h)
    X, Y = np.meshgrid(g, g)
    grid = np.column_stack([X.ravel(), Y.ravel()])
    grid = grid[np.hypot(grid[:, 0], grid[:, 1]) >= 3 * a]
    P = np.vstack(pts + [grid])
    x, y = P[:, 0], P[:, 1]
    sxx, syy, sxy = kirsch(x, y, sigma, a)
    if discretization_error:
        f = 1 - discretization_error * (h / a) ** 2
        sxx, syy, sxy = sxx * f, syy * f, sxy * f

    df = pd.DataFrame({"id": np.arange(1, len(x) + 1), "x": x, "y": y, "z": 0.0,
                       "sxx": sxx, "syy": syy, "szz": 0.0, "sxy": sxy})
    # Desplazamientos aproximados (campo lejano) con apoyo en x = −L.
    df["ux"] = sigma * (x + L) / E
    df["uy"] = -nu * sigma * y / E
    df["uz"] = 0.0
    # Reacciones en el borde izquierdo: equilibran F = σ·t·2L.
    left = np.isclose(x, -L)
    F = sigma * thickness * 2 * L
    df["rfx"] = 0.0
    df.loc[left, "rfx"] = -F / left.sum()
    df["rfy"] = 0.0
    df["rfz"] = 0.0
    if singularity and singularity != 1:
        corner = np.flatnonzero(left & np.isclose(y, -L))
        for c in ("sxx", "syy", "sxy"):
            df.loc[corner, c] = df.loc[corner, c] * singularity + (0 if c != "syy" else sigma * singularity)
    return df


def thick_cylinder_path(p: float = 20.0, ri: float = 100.0, ro: float = 150.0, n: int = 25) -> pd.DataFrame:
    """SCL radial de un cilindro de pared gruesa con fondos (Lamé). Ejes: x=radial, y=circunferencial, z=axial."""
    r = np.linspace(ri, ro, n)
    A = p * ri**2 / (ro**2 - ri**2)
    B = p * ri**2 * ro**2 / (ro**2 - ri**2)
    return pd.DataFrame({"s": r - ri, "sxx": A - B / r**2, "syy": A + B / r**2, "szz": np.full_like(r, A),
                         "sxy": 0.0, "syz": 0.0, "sxz": 0.0})


def nonlinear_steps(n_steps: int = 10, sy: float = 235.0, **plate_kw) -> pd.DataFrame:
    """Multipaso: la placa se carga hasta λ = 1 con una respuesta que se ablanda."""
    base = plate_with_hole(singularity=1.0, **plate_kw)
    frames = []
    for k, lam in enumerate(np.linspace(1 / n_steps, 1.0, n_steps), start=1):
        d = base.copy()
        for c in ("sxx", "syy", "sxy"):
            d[c] = base[c] * lam
        # Plastificación "suavizada": limita tensiones por encima de ~Sy
        vm = np.sqrt(d.sxx**2 - d.sxx * d.syy + d.syy**2 + 3 * d.sxy**2)
        cap = np.where(vm > sy, (sy + 0.05 * (vm - sy)) / vm, 1.0)
        for c in ("sxx", "syy", "sxy"):
            d[c] = d[c] * cap
        soft = 1 + 1.8 * max(0.0, lam - 0.6) ** 1.5
        for c in ("ux", "uy"):
            d[c] = base[c] * lam * soft
        for c in ("rfx",):
            d[c] = base[c] * lam
        d.insert(1, "step", k)
        d.insert(2, "time", lam)
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def _write_rpt(df: pd.DataFrame, path: Path) -> None:
    lines = [
        "*" * 80,
        "Field Output Report, written by fea_results (sintético)",
        "",
        "Source 1",
        "---------",
        "",
        "   ODB: placa.odb",
        "   Step: Step-1",
        "   Frame: Increment      1: Step Time =    1.000",
        "",
        "Loc 1 : Nodal values from source 1",
        "",
        "Output sorted by column \"Node Label\".",
        "",
        "Field Output reported at nodes for part: PLACA-1",
        "",
        f"{'Node':>10}{'COORD.COOR1':>17}{'COORD.COOR2':>17}{'S.Mises':>17}{'S.Max. Principal':>17}"
        f"{'S.Min. Principal':>17}{'U.Magnitude':>17}{'RF.RF1':>17}",
        f"{'Label':>10}{'@Loc 1':>17}{'@Loc 1':>17}{'@Loc 1':>17}{'@Loc 1':>17}{'@Loc 1':>17}{'@Loc 1':>17}{'@Loc 1':>17}",
        "-" * 146,
    ]
    from fea_results.analysis.derived import principal_stresses, von_mises_from_components

    p = principal_stresses(df.sxx, df.syy, 0, df.sxy)
    vm = von_mises_from_components(df.sxx, df.syy, 0, df.sxy)
    u = np.hypot(df.ux, df.uy)
    for i in range(len(df)):
        lines.append(f"{int(df.id.iloc[i]):>10}{df.x.iloc[i]:>17.5E}{df.y.iloc[i]:>17.5E}{vm[i]:>17.5E}"
                     f"{p[i, 0]:>17.5E}{p[i, 2]:>17.5E}{u.iloc[i]:>17.5E}{df.rfx.iloc[i]:>17.5E}")
    lines += ["", "", f"  Minimum  {vm.min():>17.5E}", "", f"  Maximum  {vm.max():>17.5E}", ""]
    path.write_text("\n".join(lines), encoding="utf-8")


def _e(v: float) -> str:
    return f"{v:12.5E}"


def _write_frd(df: pd.DataFrame, path: Path) -> None:
    n = len(df)
    L = ["    1C", f"    2C{'':18}{n:12d}{'':37}1"]
    for r in df.itertuples():
        L.append(f" -1{int(r.id):10d}{_e(r.x)}{_e(r.y)}{_e(r.z)}")
    L.append(" -3")
    L += [f"  100CL  101{_e(1.0)}{n:12d}{'':20}0    1           1",
          " -4  DISP        4    1",
          " -5  D1          1    2    1    0",
          " -5  D2          1    2    2    0",
          " -5  D3          1    2    3    0",
          " -5  ALL         1    2    0    0    1ALL"]
    for r in df.itertuples():
        L.append(f" -1{int(r.id):10d}{_e(r.ux)}{_e(r.uy)}{_e(r.uz)}")
    L.append(" -3")
    L += [f"  100CL  102{_e(1.0)}{n:12d}{'':20}0    1           1",
          " -4  STRESS      6    1"]
    for k, c in enumerate(("SXX", "SYY", "SZZ", "SXY", "SYZ", "SZX"), start=1):
        L.append(f" -5  {c:<10}  1    4    {k}    0")
    for r in df.itertuples():
        L.append(f" -1{int(r.id):10d}{_e(r.sxx)}{_e(r.syy)}{_e(r.szz)}{_e(r.sxy)}{_e(0.0)}{_e(0.0)}")
    L.append(" -3")
    L += [f"  100CL  103{_e(1.0)}{n:12d}{'':20}0    1           1",
          " -4  FORC        4    1",
          " -5  F1          1    2    1    0",
          " -5  F2          1    2    2    0",
          " -5  F3          1    2    3    0",
          " -5  ALL         1    2    0    0    1ALL"]
    for r in df.itertuples():
        L.append(f" -1{int(r.id):10d}{_e(r.rfx)}{_e(r.rfy)}{_e(r.rfz)}")
    L += [" -3", "9999"]
    path.write_text("\n".join(L) + "\n", encoding="utf-8")


def write_all(folder: str | Path) -> dict[str, Path]:
    """Genera el juego completo de ficheros de ejemplo en ``folder``."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    out: dict[str, Path] = {}

    fmt = "%.6g"
    plate = plate_with_hole(h=3.0)
    out["placa_csv"] = folder / "placa_agujero_nodal.csv"
    plate.to_csv(out["placa_csv"], index=False, float_format=fmt)

    # Estilo ANSYS Workbench, separador ';' y coma decimal (configuración regional española)
    from fea_results.analysis.derived import von_mises_from_components

    ans = pd.DataFrame({
        "Node Number": plate.id,
        "X Location (m)": plate.x / 1000, "Y Location (m)": plate.y / 1000, "Z Location (m)": 0.0,
        "Equivalent (von-Mises) Stress (Pa)": von_mises_from_components(plate.sxx, plate.syy, 0, plate.sxy) * 1e6,
        "Total Deformation (m)": np.hypot(plate.ux, plate.uy) / 1000,
    })
    out["ansys_txt"] = folder / "ansys_export_SI_coma_decimal.txt"
    ans.to_csv(out["ansys_txt"], sep=";", decimal=",", index=False, float_format=fmt)

    out["abaqus_rpt"] = folder / "abaqus_report.rpt"
    _write_rpt(plate_with_hole(h=5.0), out["abaqus_rpt"])
    out["calculix_frd"] = folder / "calculix.frd"
    _write_frd(plate_with_hole(h=5.0), out["calculix_frd"])

    for tag, h in (("gruesa", 6.0), ("media", 3.0), ("fina", 1.5)):
        p = folder / f"convergencia_malla_{tag}.csv"
        plate_with_hole(h=h, singularity=1.0, discretization_error=0.05).to_csv(p, index=False, float_format=fmt)
        out[f"conv_{tag}"] = p

    out["multipaso"] = folder / "no_lineal_multipaso.csv"
    nonlinear_steps(n_steps=8, h=5.0).to_csv(out["multipaso"], index=False, float_format=fmt)

    out["scl"] = folder / "cilindro_scl.csv"
    thick_cylinder_path().to_csv(out["scl"], index=False, float_format=fmt)

    out["fatiga_max"] = folder / "fatiga_caso_max.csv"
    plate_with_hole(h=4.0, sigma=100.0, singularity=1.0).to_csv(out["fatiga_max"], index=False, float_format=fmt)
    for k, v in optistruct_cantilever(folder / "optistruct").items():
        out[f"optistruct_{k}"] = v
    out["fatiga_min"] = folder / "fatiga_caso_min.csv"
    plate_with_hole(h=4.0, sigma=20.0, singularity=1.0).to_csv(out["fatiga_min"], index=False, float_format=fmt)
    return out


# --------------------------------------------------------------------------
# Conjunto de ficheros de Altair OptiStruct (sintético, analítico)
# --------------------------------------------------------------------------
def _fx(*vals) -> str:
    """Tarjeta Nastran en campo corto (8 caracteres)."""
    out = f"{str(vals[0]):<8}"
    for v in vals[1:]:
        s = f"{v:.6g}" if isinstance(v, float) else str(v)
        if isinstance(v, float) and "." not in s and "e" not in s:
            s += "."
        out += f"{s:>8}"[:8]
    return out


def optistruct_cantilever(folder: str | Path, L: float = 200.0, b: float = 20.0, h: float = 20.0,
                          P: float = -1000.0, E: float = 210000.0, nx: int = 20, ny: int = 4, nz: int = 2,
                          name: str = "voladizo") -> dict[str, Path]:
    """Viga en voladizo de CHEXA con resultados de Euler-Bernoulli en formato OptiStruct.

    Genera ``.fem`` (modelo), ``.disp``, ``.strs``, ``.spcf`` (ASCII OPTI) y un
    ``.out`` resumido. Carga ``P`` [N] en dirección Y en el extremo libre
    (x = L), empotramiento en x = 0. Solución:

    * σxx = −P (L − x) y / Iz,  τxy = P/(2·Iz)·(h²/4 − y²)
    * v(x) = P x² (3L − x) / (6 E Iz)
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    Iz = b * h**3 / 12
    xs, ys, zs = np.linspace(0, L, nx + 1), np.linspace(-h / 2, h / 2, ny + 1), np.linspace(-b / 2, b / 2, nz + 1)
    nid = {}
    grids = []
    k = 1
    for i, x in enumerate(xs):
        for j, y in enumerate(ys):
            for m, z in enumerate(zs):
                nid[i, j, m] = k
                grids.append((k, x, y, z))
                k += 1
    elems = []
    e = 1
    for i in range(nx):
        for j in range(ny):
            for m in range(nz):
                ns = [nid[i, j, m], nid[i + 1, j, m], nid[i + 1, j + 1, m], nid[i, j + 1, m],
                      nid[i, j, m + 1], nid[i + 1, j, m + 1], nid[i + 1, j + 1, m + 1], nid[i, j + 1, m + 1]]
                elems.append((e, ns))
                e += 1
    tip = [n for (i, j, m), n in nid.items() if i == nx]
    root = [n for (i, j, m), n in nid.items() if i == 0]

    fem = ["$ Modelo sintético generado por fea_results (viga en voladizo)", "DISPLACEMENT(OPTI) = ALL",
           "STRESS(OPTI) = ALL", "SPCFORCE(OPTI) = ALL", "SUBCASE       1", "  LABEL = Carga en extremo",
           "  SPC =        1", "  LOAD =        2", "BEGIN BULK"]
    fem += [_fx("GRID", n, "", float(x), float(y), float(z)) for n, x, y, z in grids]
    for eid, ns in elems:
        fem.append(_fx("CHEXA", eid, 1, *ns[:6]) + "+E" + str(eid))
        fem.append(_fx("+E" + str(eid), *ns[6:]))
    fem += [_fx("PSOLID", 1, 1), _fx("MAT1", 1, E, "", 0.3, 7.85e-9)]
    fem += [_fx("FORCE", 2, n, 0, P / len(tip), 0.0, 1.0, 0.0) for n in tip]
    for i in range(0, len(root), 6):  # SPC1 en campo corto: 6 nodos por tarjeta
        fem.append(_fx("SPC1", 1, 123456, *root[i:i + 6]))
    fem.append("ENDDATA")

    # Resultados analíticos
    def fmt_row(vals):
        return f"{int(vals[0]):>8}" + "".join(f"{v:>14.6E}" for v in vals[1:])

    disp_rows = []
    for n, x, y, z in grids:
        v = P * x**2 * (3 * L - x) / (6 * E * Iz)
        theta = P * x * (2 * L - x) / (2 * E * Iz)
        disp_rows.append(fmt_row([n, -y * theta, v, 0.0, 0.0, 0.0, theta]))
    xyz = {n: np.array([x, y, z]) for n, x, y, z in grids}
    strs_rows = []
    for eid, ns in elems:
        c = np.mean([xyz[n] for n in ns], axis=0)
        sxx = -P * (L - c[0]) * c[1] / Iz
        txy = P / (2 * Iz) * (h**2 / 4 - c[1] ** 2)
        vm = float(np.sqrt(sxx**2 + 3 * txy**2))
        strs_rows.append(fmt_row([eid, vm, sxx, 0.0, 0.0, txy, 0.0, 0.0]))
    spcf_rows = [fmt_row([n, 0.0, -P / len(root), 0.0, 0.0, 0.0, 0.0]) for n in root]

    def opti(rows, n):
        return "\n".join([f"ITERATION {0:>10}{1:>10}", f"{1:>10}{n:>10}      LOAD", *rows]) + "\n"

    out = {
        "fem": folder / f"{name}.fem", "disp": folder / f"{name}.disp", "strs": folder / f"{name}.strs",
        "spcf": folder / f"{name}.spcf", "out": folder / f"{name}.out",
    }
    out["fem"].write_text("\n".join(fem) + "\n", encoding="utf-8")
    out["disp"].write_text(opti(disp_rows, len(disp_rows)), encoding="utf-8")
    out["strs"].write_text(opti(strs_rows, len(strs_rows)), encoding="utf-8")
    out["spcf"].write_text(opti(spcf_rows, len(spcf_rows)), encoding="utf-8")
    mass = 7.85e-9 * L * b * h
    out["out"].write_text("\n".join([
        "  ********************************************************",
        "  **  OptiStruct 2024.1  (fichero .out sintético de ejemplo)",
        "  ********************************************************",
        "",
        f"  Number of grids              : {len(grids)}",
        f"  Number of elements           : {len(elems)}",
        "",
        "  *** WARNING # 1234 (ejemplo)",
        "      Element quality check: aspect ratio above warning limit for 0 elements.",
        "",
        f"  Total Mass       =  {mass:.6E}",
        f"  Total Volume     =  {L * b * h:.6E}",
        f"  Subcase 1 Compliance =  {abs(P) * abs(P * L**3 / (3 * E * Iz)) / 2:.6E}",
        "",
        "  ANALYSIS COMPLETED.",
    ]) + "\n", encoding="utf-8")
    return out
