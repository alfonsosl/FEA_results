"""Linealización de tensiones a lo largo de una SCL (*Stress Classification Line*).

Implementa la integración de tensiones de **ASME BPVC Sec. VIII Div. 2,
Anexo 5-A** (método de integración de tensiones):

* Membrana:  σ_m,ij = (1/t) ∫₀ᵗ σ_ij dx
* Flexión (en las superficies):  σ_b,ij = (6/t²) ∫₀ᵗ σ_ij (t/2 − x) dx
  con signo + en x = 0 y − en x = t.
* Pico: σ_F = σ_total − (σ_m + σ_b · (1 − 2x/t))

Modos normativos (``code``)
---------------------------
* ``"generic"`` (por defecto, retrocompatible): linealiza en los ejes de entrada
  con el ``no_bending`` indicado (vacío por defecto).
* ``"asme_viii_2"``: rota el tensor al sistema ortonormal local de la SCL
  (eje 1 = a lo largo del espesor) y fija flexión nula en la componente normal
  al espesor (``sxx`` local) y los cortantes transversales (``sxy``, ``sxz``
  locales) según §5.A.4.2, conservando ``syy``, ``szz`` y ``syz`` para garantizar
  invariancia rotacional exacta alrededor del eje de la SCL.
* ``"asme_viii_2_axisymmetric"``: igual que ``"asme_viii_2"``, excluyendo
  también ``syz`` de la flexión (solo las dos normales ortogonales a la SCL).

Criterios equivalentes: ``"von_mises"`` (ASME VIII-2 actual) o ``"tresca"``
(intensidad de tensión σ_1 − σ_3, ASME Sec. III / ediciones previas).

Para el rango primario + secundario ``Δ(P_L + P_b + Q) ≤ S_PS`` entre dos
estados de carga use :func:`linearize_range`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fea_results.analysis.derived import TENSOR_COMPONENTS, von_mises_from_components

LINEARIZATION_CODES = ("generic", "asme_viii_2", "asme_viii_2_axisymmetric")
EQUIVALENT_CRITERIA = ("von_mises", "tresca")
INTEGRATION_METHODS = ("simpson", "trapezoid")
SAMPLING_METHODS = ("mls", "linear", "idw")

_TRAPEZOID = getattr(np, "trapezoid", None) or np.trapz


@dataclass
class LinearizationResult:
    thickness: float
    membrane: dict[str, float]
    bending: dict[str, float]
    pm: float
    pm_pb_start: float
    pm_pb_end: float
    total_start: float
    total_end: float
    peak_max: float
    profile: pd.DataFrame
    checks: pd.DataFrame | None = None
    equivalent: str = "von_mises"
    code: str = "generic"
    local_frame: bool = False
    rotation_matrix: np.ndarray | None = None
    no_bending: tuple[str, ...] = ()
    warnings: list[str] = field(default_factory=list)

    @property
    def pm_pb(self) -> float:
        return max(self.pm_pb_start, self.pm_pb_end)


def tresca_from_components(
    sxx: np.ndarray,
    syy: np.ndarray,
    szz: np.ndarray,
    sxy: np.ndarray,
    syz: np.ndarray,
    sxz: np.ndarray,
) -> np.ndarray:
    """Intensidad de tensión de Tresca (σ_1 − σ_3) a partir de las 6 componentes."""
    sxx = np.asarray(sxx, dtype=float)
    syy = np.asarray(syy, dtype=float)
    szz = np.asarray(szz, dtype=float)
    sxy = np.asarray(sxy, dtype=float)
    syz = np.asarray(syz, dtype=float)
    sxz = np.asarray(sxz, dtype=float)
    n = sxx.shape[0]
    tensors = np.empty((n, 3, 3), dtype=float)
    tensors[:, 0, 0] = sxx
    tensors[:, 1, 1] = syy
    tensors[:, 2, 2] = szz
    tensors[:, 0, 1] = tensors[:, 1, 0] = sxy
    tensors[:, 1, 2] = tensors[:, 2, 1] = syz
    tensors[:, 0, 2] = tensors[:, 2, 0] = sxz
    eigvals = np.linalg.eigvalsh(tensors)
    return eigvals[:, 2] - eigvals[:, 0]


def _equivalent_stress(comps: dict[str, np.ndarray], equivalent: str) -> np.ndarray:
    if equivalent == "von_mises":
        return von_mises_from_components(**comps)
    if equivalent == "tresca":
        return tresca_from_components(**comps)
    raise ValueError(f"Criterio equivalente desconocido '{equivalent}'. Válidos: {EQUIVALENT_CRITERIA}")


def scl_rotation_matrix(
    p0: np.ndarray | tuple[float, float, float],
    p1: np.ndarray | tuple[float, float, float],
    ref_axis: np.ndarray | tuple[float, float, float] | None = None,
) -> np.ndarray:
    """Construye la matriz ortonormal Q (det = +1) del sistema local de la SCL.

    * Fila 0 (e_1): dirección a lo largo del espesor (p0 → p1).
    * Fila 1 (e_2): dirección ortogonal a e_1 alineada con ``ref_axis`` si se da.
    * Fila 2 (e_3): e_1 × e_2.

    La transformación de un vector es ``v_loc = Q @ v_glob`` y la del tensor de
    tensiones es ``σ_loc = Q @ σ_glob @ Q.T``.
    """
    v = np.asarray(p1, dtype=float) - np.asarray(p0, dtype=float)
    norm = float(np.linalg.norm(v))
    if not np.isfinite(norm) or norm <= 0.0:
        raise ValueError("Los extremos p0 y p1 de la SCL deben ser distintos y finitos.")
    e1 = v / norm

    if ref_axis is not None:
        r = np.asarray(ref_axis, dtype=float)
        r_proj = r - float(np.dot(r, e1)) * e1
        r_norm = float(np.linalg.norm(r_proj))
        if not np.isfinite(r_norm) or r_norm <= 1e-12:
            raise ValueError("ref_axis es colineal con la dirección de la SCL o nulo.")
        e2 = r_proj / r_norm
    else:
        # Elegir eje global menos colineal con e1 para estabilidad numérica
        candidates = np.eye(3, dtype=float)
        dots = np.abs(candidates @ e1)
        r = candidates[int(np.argmin(dots))]
        r_proj = r - float(np.dot(r, e1)) * e1
        e2 = r_proj / float(np.linalg.norm(r_proj))

    e3 = np.cross(e1, e2)
    e3 /= float(np.linalg.norm(e3))
    return np.vstack([e1, e2, e3])


def rotate_stress_components(comps: dict[str, np.ndarray], q: np.ndarray) -> dict[str, np.ndarray]:
    """Transforma un diccionario de componentes del tensor mediante σ_loc = Q · σ · Qᵀ."""
    q = np.asarray(q, dtype=float)
    if q.shape != (3, 3):
        raise ValueError("La matriz de rotación Q debe ser de forma (3, 3).")
    n = len(comps["sxx"])
    tensors = np.empty((n, 3, 3), dtype=float)
    tensors[:, 0, 0] = comps["sxx"]
    tensors[:, 1, 1] = comps["syy"]
    tensors[:, 2, 2] = comps["szz"]
    tensors[:, 0, 1] = tensors[:, 1, 0] = comps["sxy"]
    tensors[:, 1, 2] = tensors[:, 2, 1] = comps["syz"]
    tensors[:, 0, 2] = tensors[:, 2, 0] = comps["sxz"]

    rot = np.einsum("ij,njk,lk->nil", q, tensors, q)
    return {
        "sxx": rot[:, 0, 0].copy(),
        "syy": rot[:, 1, 1].copy(),
        "szz": rot[:, 2, 2].copy(),
        "sxy": rot[:, 0, 1].copy(),
        "syz": rot[:, 1, 2].copy(),
        "sxz": rot[:, 0, 2].copy(),
    }


def _integrate(y: np.ndarray, x: np.ndarray, method: str = "simpson") -> float:
    if method == "simpson":
        from scipy.integrate import simpson

        return float(simpson(y, x=x))
    if method == "trapezoid":
        return float(_TRAPEZOID(y, x))
    raise ValueError(f"Método de integración desconocido '{method}'. Válidos: {INTEGRATION_METHODS}")


def _extract_path_coords(df: pd.DataFrame) -> np.ndarray | None:
    if not {"x", "y"}.issubset(df.columns):
        return None
    z = df["z"].to_numpy(float) if "z" in df.columns else np.zeros(len(df), dtype=float)
    coords = np.column_stack([df["x"].to_numpy(float), df["y"].to_numpy(float), z])
    if not np.all(np.isfinite(coords)):
        return None
    return coords


def _check_path_geometry(coords: np.ndarray, x: np.ndarray, t: float, warnings: list[str]) -> None:
    """Verifica rectitud de la SCL y coherencia entre ``s`` y la longitud geométrica."""
    p0, p1 = coords[0], coords[-1]
    seg_len = float(np.linalg.norm(p1 - p0))
    if seg_len <= 0.0:
        return
    if abs(seg_len - t) / max(t, seg_len) > 0.02:
        warnings.append(
            f"La longitud de la columna de distancia ({t:.3g}) difiere > 2 % de la distancia "
            f"euclídea entre extremos ({seg_len:.3g}): verifique que la SCL sea recta."
        )
    e1 = (p1 - p0) / seg_len
    rel = coords - p0
    proj = (rel @ e1)[:, None] * e1[None, :]
    dev = float(np.max(np.linalg.norm(rel - proj, axis=1)))
    if dev > 0.01 * seg_len:
        warnings.append(
            f"Los puntos de la SCL se desvían hasta {dev:.3g} ({100 * dev / seg_len:.1f} % del espesor) "
            "de una línea recta (ASME VIII-2 Anexo 5-A exige una SCL recta y normal a las superficies)."
        )


def linearize(
    path: pd.DataFrame,
    distance_col: str = "s",
    no_bending: tuple[str, ...] | None = None,
    allowable: float | None = None,
    sps: float | None = None,
    *,
    code: str = "generic",
    equivalent: str = "von_mises",
    method: str = "simpson",
    transform_to_local: bool | None = None,
    scl_axis: tuple[float, float, float] | np.ndarray | None = None,
    ref_axis: tuple[float, float, float] | np.ndarray | None = None,
    allowable_local: float | None = None,
) -> LinearizationResult:
    """Linealiza las tensiones de una SCL.

    Parameters
    ----------
    path:
        Tabla con la distancia a lo largo de la SCL (``distance_col``) y las
        componentes de tensión disponibles (``sxx``…``sxz``; mínimo ``sxx``,
        ``syy``). Se recomiendan ≥ 20 puntos.
    no_bending:
        Componentes excluidas de la flexión. Si es ``None``, se asigna según
        ``code``: ``()`` en ``"generic"``, ``("sxx", "sxy", "sxz")`` en
        ``"asme_viii_2"``, ``("sxx", "sxy", "sxz", "syz")`` en
        ``"asme_viii_2_axisymmetric"``.
    allowable:
        Tensión admisible S [MPa]. Si se da, se genera la tabla de comprobación.
    sps:
        Límite de rango primario + secundario. Por defecto 3·S.
    code:
        ``"generic"``, ``"asme_viii_2"`` o ``"asme_viii_2_axisymmetric"``.
    equivalent:
        ``"von_mises"`` (por defecto) o ``"tresca"``.
    method:
        Integración numérica: ``"simpson"`` (por defecto) o ``"trapezoid"``.
    transform_to_local:
        Si es ``True``, rota el tensor al sistema local de la SCL (eje 1 a lo
        largo del espesor) usando las coordenadas ``x, y, z`` del path o ``scl_axis``.
        Por defecto ``True`` cuando ``code`` es ASME y hay geometría disponible.
    """
    if code not in LINEARIZATION_CODES:
        raise ValueError(f"Código desconocido '{code}'. Válidos: {LINEARIZATION_CODES}")
    if equivalent not in EQUIVALENT_CRITERIA:
        raise ValueError(f"Criterio equivalente desconocido '{equivalent}'. Válidos: {EQUIVALENT_CRITERIA}")
    if method not in INTEGRATION_METHODS:
        raise ValueError(f"Método de integración desconocido '{method}'. Válidos: {INTEGRATION_METHODS}")
    if distance_col not in path.columns:
        raise ValueError(f"Falta la columna de distancia '{distance_col}'.")
    if not {"sxx", "syy"}.issubset(path.columns):
        raise ValueError("Se necesitan al menos las componentes sxx y syy.")

    df = path.sort_values(distance_col).reset_index(drop=True)
    x_raw = df[distance_col].to_numpy(float)
    if not np.all(np.isfinite(x_raw)):
        raise ValueError(f"La columna '{distance_col}' contiene valores NaN o infinitos.")
    x = x_raw - x_raw[0]
    t = float(x[-1]) if len(x) else 0.0
    if t <= 0.0 or len(x) < 3:
        raise ValueError("La SCL necesita al menos 3 puntos y longitud positiva.")
    if np.any(np.diff(x) <= 0.0):
        raise ValueError(
            f"La columna '{distance_col}' contiene puntos duplicados o no estrictamente crecientes; "
            "elimine duplicados en interfaces antes de integrar."
        )

    warnings: list[str] = []
    if len(x) < 20:
        warnings.append(
            f"La SCL solo tiene {len(x)} puntos; ASME VIII-2 / buenas prácticas recomiendan ≥ 20 puntos "
            "a través del espesor."
        )

    comps: dict[str, np.ndarray] = {}
    for c in TENSOR_COMPONENTS:
        if c in df.columns:
            arr = df[c].to_numpy(float)
            if not np.all(np.isfinite(arr)):
                raise ValueError(f"La componente '{c}' contiene valores NaN o infinitos.")
            comps[c] = arr
        else:
            comps[c] = np.zeros_like(x)

    coords = _extract_path_coords(df)
    if coords is not None:
        _check_path_geometry(coords, x, t, warnings)

    is_asme = code in ("asme_viii_2", "asme_viii_2_axisymmetric")
    if transform_to_local is None:
        do_rotate = is_asme and (coords is not None or scl_axis is not None)
    else:
        do_rotate = bool(transform_to_local)

    q_mat: np.ndarray | None = None
    if do_rotate:
        if scl_axis is not None:
            axis = np.asarray(scl_axis, dtype=float)
            q_mat = scl_rotation_matrix(np.zeros(3), axis, ref_axis=ref_axis)
        elif coords is not None:
            q_mat = scl_rotation_matrix(coords[0], coords[-1], ref_axis=ref_axis)
        else:
            raise ValueError(
                "transform_to_local=True requiere columnas 'x', 'y' (y opcionalmente 'z') o indicar 'scl_axis'."
            )
        comps = rotate_stress_components(comps, q_mat)
    elif is_asme:
        warnings.append(
            "Modo ASME sin coordenadas (x, y, z) ni scl_axis: se asume que las componentes de entrada "
            "ya están en el sistema local de la SCL (sxx = dirección del espesor)."
        )

    if no_bending is None:
        if code == "asme_viii_2":
            eff_no_bending: tuple[str, ...] = ("sxx", "sxy", "sxz")
        elif code == "asme_viii_2_axisymmetric":
            eff_no_bending = ("sxx", "sxy", "sxz", "syz")
        else:
            eff_no_bending = ()
            warnings.append(
                "Flexión calculada sobre las 6 componentes (modo 'generic'). Para cumplimiento estricto "
                "de ASME VIII Div. 2 Anexo 5-A use code='asme_viii_2'."
            )
    else:
        invalid_nb = [c for c in no_bending if c not in TENSOR_COMPONENTS]
        if invalid_nb:
            raise ValueError(f"Componentes inválidas en no_bending: {invalid_nb}")
        eff_no_bending = tuple(no_bending)

    mem = {c: _integrate(v, x, method) / t for c, v in comps.items()}
    ben = {
        c: (0.0 if c in eff_no_bending else 6.0 / (t**2) * _integrate(v * (t / 2.0 - x), x, method))
        for c, v in comps.items()
    }

    lin = {c: mem[c] + ben[c] * (1.0 - 2.0 * x / t) for c in comps}
    peak = {c: comps[c] - lin[c] for c in comps}

    vm_total = von_mises_from_components(**comps)
    vm_lin = von_mises_from_components(**lin)
    vm_peak = von_mises_from_components(**peak)
    vm_pm = float(von_mises_from_components(**{c: np.array([mem[c]]) for c in comps})[0])

    if equivalent == "von_mises":
        eq_total, eq_lin, eq_peak, pm = vm_total, vm_lin, vm_peak, vm_pm
    else:
        eq_total = _equivalent_stress(comps, equivalent)
        eq_lin = _equivalent_stress(lin, equivalent)
        eq_peak = _equivalent_stress(peak, equivalent)
        pm = float(_equivalent_stress({c: np.array([mem[c]]) for c in comps}, equivalent)[0])

    profile = pd.DataFrame({
        "s": x,
        "total_vm": vm_total,
        "membrana_vm": np.full_like(x, vm_pm),
        "memb+flex_vm": vm_lin,
        "pico_vm": vm_peak,
        "total_eq": eq_total,
        "membrana_eq": np.full_like(x, pm),
        "memb+flex_eq": eq_lin,
        "pico_eq": eq_peak,
    })

    res = LinearizationResult(
        thickness=t,
        membrane=mem,
        bending=ben,
        pm=pm,
        pm_pb_start=float(eq_lin[0]),
        pm_pb_end=float(eq_lin[-1]),
        total_start=float(eq_total[0]),
        total_end=float(eq_total[-1]),
        peak_max=float(np.max(eq_peak)),
        profile=profile,
        equivalent=equivalent,
        code=code,
        local_frame=q_mat is not None,
        rotation_matrix=q_mat,
        no_bending=eff_no_bending,
        warnings=warnings,
    )

    if allowable is not None:
        if allowable <= 0.0 or not np.isfinite(allowable):
            raise ValueError("La tensión admisible 'allowable' debe ser positiva y finita.")
        pl_pb_lim = allowable_local if allowable_local is not None else 1.5 * allowable
        sps_lim = sps if sps is not None else 3.0 * allowable
        rows = [
            ("Pm (membrana general)", res.pm, allowable),
            ("PL + Pb (membrana + flexión)", res.pm_pb, pl_pb_lim),
            ("PL + Pb + Q (rango primario + secundario)", res.pm_pb, sps_lim),
        ]
        res.checks = pd.DataFrame(
            [
                {
                    "categoría": n,
                    "valor [MPa]": v,
                    "límite [MPa]": lim,
                    "utilización [%]": 100.0 * v / lim,
                    "cumple": "sí" if v <= lim else "NO",
                }
                for n, v, lim in rows
            ]
        )
        res.warnings.append(
            "La comprobación 'PL + Pb + Q' sobre un único estado asume estado de referencia nulo "
            "(ciclo 0 → carga). Para rangos entre dos estados use linearize_range()."
        )
    return res


def linearize_range(
    path_a: pd.DataFrame,
    path_b: pd.DataFrame,
    distance_col: str = "s",
    no_bending: tuple[str, ...] | None = None,
    allowable: float | None = None,
    sps: float | None = None,
    *,
    code: str = "asme_viii_2",
    equivalent: str = "von_mises",
    method: str = "simpson",
    transform_to_local: bool | None = None,
    scl_axis: tuple[float, float, float] | np.ndarray | None = None,
    ref_axis: tuple[float, float, float] | np.ndarray | None = None,
) -> LinearizationResult:
    """Linealiza el rango de tensiones Δσ = σ^(A) − σ^(B) entre dos estados (ASME VIII-2 §5.5.6.1).

    Evalúa el rango primario + secundario ``Δ(P_L + P_b + Q) ≤ S_PS`` (por defecto 3·S)
    necesario para la protección frente a *ratcheting* / colapso incremental y el
    rango total ``Δ(P_L + P_b + Q + F)`` para fatiga.
    """
    if distance_col not in path_a.columns or distance_col not in path_b.columns:
        raise ValueError(f"Ambos paths deben contener la columna '{distance_col}'.")

    da = path_a.sort_values(distance_col).reset_index(drop=True)
    db = path_b.sort_values(distance_col).reset_index(drop=True)
    sa = da[distance_col].to_numpy(float)
    sb = db[distance_col].to_numpy(float)
    if not (np.all(np.isfinite(sa)) and np.all(np.isfinite(sb))):
        raise ValueError("Las columnas de distancia contienen valores NaN o infinitos.")

    sa_rel = sa - sa[0]
    sb_rel = sb - sb[0]
    ta, tb = float(sa_rel[-1]), float(sb_rel[-1])
    if ta <= 0.0 or tb <= 0.0:
        raise ValueError("Ambos paths deben tener longitud positiva.")
    if abs(ta - tb) / max(ta, tb) > 1e-2:
        raise ValueError(
            f"Los dos estados tienen espesores incompatibles ({ta:.4g} frente a {tb:.4g})."
        )

    diff_df = pd.DataFrame({distance_col: sa_rel})
    for coord in ("x", "y", "z"):
        if coord in da.columns:
            diff_df[coord] = da[coord].to_numpy(float)

    same_grid = (len(sa_rel) == len(sb_rel)) and np.allclose(sa_rel, sb_rel, rtol=1e-6, atol=1e-9)
    for c in TENSOR_COMPONENTS:
        if c in da.columns or c in db.columns:
            va = da[c].to_numpy(float) if c in da.columns else np.zeros_like(sa_rel)
            vb_raw = db[c].to_numpy(float) if c in db.columns else np.zeros_like(sb_rel)
            vb = vb_raw if same_grid else np.interp(sa_rel, sb_rel, vb_raw)
            diff_df[c] = va - vb

    res = linearize(
        diff_df,
        distance_col=distance_col,
        no_bending=no_bending,
        allowable=None,
        code=code,
        equivalent=equivalent,
        method=method,
        transform_to_local=transform_to_local,
        scl_axis=scl_axis,
        ref_axis=ref_axis,
    )

    if allowable is not None:
        if allowable <= 0.0 or not np.isfinite(allowable):
            raise ValueError("La tensión admisible 'allowable' debe ser positiva y finita.")
        sps_lim = sps if sps is not None else 3.0 * allowable
        rows = [
            ("Δ(PL + Pb + Q) (rango primario + secundario)", res.pm_pb, sps_lim),
        ]
        res.checks = pd.DataFrame(
            [
                {
                    "categoría": n,
                    "valor [MPa]": v,
                    "límite [MPa]": lim,
                    "utilización [%]": 100.0 * v / lim,
                    "cumple": "sí" if v <= lim else "NO",
                }
                for n, v, lim in rows
            ]
        )
    return res


def _sample_mls(
    coords: np.ndarray,
    values: np.ndarray,
    pts: np.ndarray,
    k: int,
    tree,
) -> tuple[np.ndarray, np.ndarray]:
    """Interpolación local lineal ponderada (Moving Least Squares).

    Reproduce exactamente perfiles lineales en las superficies frontera (x = 0 y
    x = t) sin el sesgo hacia el interior propio de IDW y sin triangular a través
    de huecos en geometrías no convexas.
    """
    n_nodes = len(coords)
    active_dims = np.where(np.ptp(coords, axis=0) > 1e-10)[0]
    d_act = len(active_dims)
    k_eff = min(max(int(k), d_act + 4), n_nodes)

    d, idx = tree.query(pts, k=k_eff)
    if k_eff == 1:
        d = d[:, None]
        idx = idx[:, None]

    out = np.empty((len(pts), values.shape[1]), dtype=float)
    for i in range(len(pts)):
        di = d[i]
        ii = idx[i]
        if di[0] <= 1e-12:
            out[i] = values[ii[0]]
            continue

        yi = values[ii]
        if d_act == 0 or k_eff <= d_act:
            w = 1.0 / np.maximum(di, 1e-12) ** 2
            w /= w.sum()
            out[i] = w @ yi
            continue

        h = max(float(di[-1]), 1e-12)
        dx = (coords[ii][:, active_dims] - pts[i, active_dims]) / h
        w = 1.0 / (di / h + 1e-3) ** 2
        w_sqrt = np.sqrt(w)

        design = np.column_stack([np.ones(k_eff, dtype=float), dx])
        aw = design * w_sqrt[:, None]
        yw = yi * w_sqrt[:, None]
        coef, _, rank, svals = np.linalg.lstsq(aw, yw, rcond=1e-6)

        cond_ok = (rank == d_act + 1) and (svals[-1] / max(svals[0], 1e-30) > 1e-4)
        if cond_ok and np.all(np.isfinite(coef[0])):
            out[i] = coef[0]
        else:
            w_idw = 1.0 / np.maximum(di, 1e-12) ** 2
            w_idw /= w_idw.sum()
            out[i] = w_idw @ yi

    return out, d[:, 0]


def sample_along_line(
    rs,
    p0,
    p1,
    n_points: int = 30,
    fields: tuple[str, ...] = TENSOR_COMPONENTS,
    k: int = 4,
    *,
    method: str = "mls",
    max_dist: float | None = None,
) -> pd.DataFrame:
    """Muestrea campos nodales a lo largo del segmento p0→p1.

    Parameters
    ----------
    method:
        * ``"mls"`` (por defecto): ajuste lineal local ponderado (*Moving Least
          Squares*), exacto para perfiles lineales incluso en las caras x = 0 y
          x = t y seguro en geometrías con huecos.
        * ``"linear"``: interpolación lineal baricéntrica (Delaunay sobre las
          dimensiones activas, con respaldo MLS en fronteras numéricas).
        * ``"idw"``: inverso de la distancia al cuadrado con ``k`` vecinos
          (puede subestimar picos superficiales de flexión).
    max_dist:
        Distancia máxima admisible al nodo más cercano [mm]. Si se supera,
        lanza ``ValueError`` (evita inventar tensiones fuera del sólido o a
        través de un hueco).
    """
    from scipy.spatial import cKDTree

    if method not in SAMPLING_METHODS:
        raise ValueError(f"Método de muestreo desconocido '{method}'. Válidos: {SAMPLING_METHODS}")
    if n_points < 3:
        raise ValueError("n_points debe ser al menos 3.")

    rs = rs.last_step()
    p0_arr, p1_arr = np.asarray(p0, dtype=float), np.asarray(p1, dtype=float)
    if p0_arr.shape != (3,) or p1_arr.shape != (3,):
        raise ValueError("p0 y p1 deben ser coordenadas 3D (x, y, z).")
    if float(np.linalg.norm(p1_arr - p0_arr)) <= 0.0:
        raise ValueError("p0 y p1 deben ser distintos.")

    pts = p0_arr + np.linspace(0.0, 1.0, n_points)[:, None] * (p1_arr - p0_arr)
    coords = rs.coords
    if len(coords) == 0:
        raise ValueError("El conjunto de resultados está vacío.")

    present_fields = [f for f in fields if f in rs.data.columns]
    values = np.column_stack([rs.data[f].to_numpy(float) for f in present_fields]) if present_fields else np.empty((len(coords), 0))

    tree = cKDTree(coords)
    if method == "idw":
        k_eff = min(max(int(k), 1), len(coords))
        d, idx = tree.query(pts, k=k_eff)
        if k_eff == 1:
            d, idx = d[:, None], idx[:, None]
        w = 1.0 / np.maximum(d, 1e-12) ** 2
        w /= w.sum(axis=1, keepdims=True)
        sampled = np.einsum("ij,ijk->ik", w, values[idx]) if present_fields else np.empty((n_points, 0))
        d_nearest = d[:, 0]
    elif method == "mls":
        sampled, d_nearest = _sample_mls(coords, values, pts, k=k, tree=tree)
    else:
        # Interpolación baricéntrica sobre dimensiones activas
        d_nearest, _ = tree.query(pts, k=1)
        active_dims = np.where(np.ptp(coords, axis=0) > 1e-10)[0]
        sampled = np.full((n_points, len(present_fields)), np.nan, dtype=float)
        if present_fields:
            if len(active_dims) == 1:
                order = np.argsort(coords[:, active_dims[0]])
                x_src = coords[order, active_dims[0]]
                x_dst = pts[:, active_dims[0]]
                in_bounds = (x_dst >= x_src[0] - 1e-9) & (x_dst <= x_src[-1] + 1e-9)
                for j in range(len(present_fields)):
                    sampled[in_bounds, j] = np.interp(x_dst[in_bounds], x_src, values[order, j])
            elif len(active_dims) >= 2 and len(coords) >= len(active_dims) + 1:
                from scipy.interpolate import LinearNDInterpolator

                interp = LinearNDInterpolator(coords[:, active_dims], values)
                sampled = interp(pts[:, active_dims])
            # Respaldo MLS para puntos con NaN por tolerancia numérica en borde
            nan_rows = np.any(np.isnan(sampled), axis=1)
            if np.any(nan_rows):
                fallback, _ = _sample_mls(coords, values, pts[nan_rows], k=k, tree=tree)
                sampled[nan_rows] = fallback

    if max_dist is not None and float(np.max(d_nearest)) > float(max_dist):
        raise ValueError(
            f"El segmento p0→p1 se aleja hasta {float(np.max(d_nearest)):.3g} mm del nodo más cercano "
            f"(máximo admisible {max_dist:g} mm): la SCL puede estar atravesando un hueco o saliendo del sólido."
        )

    # Estimación del espaciado local de malla para señalizar salida del dominio
    if len(coords) >= 2:
        nn_dists, _ = tree.query(coords, k=2)
        h_mesh = float(np.median(nn_dists[:, 1]))
        in_domain = d_nearest <= max(2.5 * h_mesh, 1e-6)
    else:
        in_domain = np.ones(n_points, dtype=bool)
        
    out = pd.DataFrame({
        "s": np.linalg.norm(pts - p0_arr, axis=1),
        "x": pts[:, 0],
        "y": pts[:, 1],
        "z": pts[:, 2],
    })
    for j, f in enumerate(present_fields):
        out[f] = sampled[:, j]
    out["dist. al nodo más cercano [mm]"] = d_nearest
    out["en_dominio"] = in_domain
    return out