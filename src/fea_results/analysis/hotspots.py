"""Localización y caracterización de zonas críticas (*hot spots*).

Pasos:

1. Se seleccionan los nodos cuyo valor supera un umbral (por defecto, el
   percentil 99 del campo).
2. Se agrupan espacialmente (árbol k-d + componentes conexas) usando una
   distancia de fusión proporcional al tamaño medio de malla.
3. Para el pico de cada grupo se calculan indicadores **heurísticos**:

   * ``drop``: caída relativa del valor desde el pico hasta la media de sus
     *k* vecinos más próximos, ``1 − σ̄_vec / σ_pico``. Caídas grandes indican
     un gradiente mal resuelto (malla gruesa) o una singularidad.
   * ``chi``: gradiente relativo aproximado χ* ≈ (σ_pico − σ̄_vec) /
     (σ_pico · d̄) [1/mm], magnitud usada por la FKM para el efecto soporte.
   * ``near_constraint``: el pico está a menos de 2·d̄ de un nodo con reacción
     no nula (apoyo). Las tensiones en apoyos puntuales/rígidos suelen ser
     singularidades numéricas, no tensiones reales.
   * ``isolated``: el grupo tiene ≤ 2 nodos.

Estos indicadores **no sustituyen** a un estudio de convergencia de malla
(:mod:`fea_results.analysis.convergence`), pero ayudan a priorizar dónde
hacerlo. En mallas 3D sólidas la caída hacia el interior de la pieza es en
parte física (gradiente en la dirección normal a la superficie); interprétese
con criterio.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from fea_results.model import ResultSet


@dataclass
class HotSpot:
    rank: int
    field: str
    peak: float
    id_peak: object
    location: tuple[float, float, float]
    centroid: tuple[float, float, float]
    n_nodes: int
    mesh_size: float
    neighbour_mean: float
    drop: float
    chi: float
    near_constraint: bool
    distance_to_constraint: float | None
    isolated: bool
    flags: list[str] = field(default_factory=list)

    @property
    def suspicious(self) -> bool:
        """True si el pico presenta indicios de singularidad/artefacto numérico."""
        return self.near_constraint or (self.isolated and self.drop > 0.3)


def top_n(rs: ResultSet, field: str, n: int = 10, largest: bool = True) -> pd.DataFrame:
    """Los ``n`` nodos/elementos con valores más altos (o más bajos)."""
    cols = [c for c in ("id", "x", "y", "z") if c in rs.data] + [field]
    sub = rs.data[cols].dropna(subset=[field])
    sub = sub.nlargest(n, field) if largest else sub.nsmallest(n, field)
    return sub.reset_index(drop=True)


def constrained_mask(rs: ResultSet, rel_tol: float = 1e-6) -> np.ndarray:
    """Nodos con reacción no nula (apoyos). Sin reacciones, usa los nodos SPC del modelo (``.fem``)."""
    cols = [c for c in ("rfx", "rfy", "rfz", "rf") if c in rs.data]
    if not cols:
        ids = rs.metadata.get("constrained_ids")
        if ids and "id" in rs.data and rs.entity == "node":
            return rs.data["id"].isin(set(ids)).to_numpy()
        return np.zeros(len(rs), dtype=bool)
    rf = np.abs(rs.data[cols].fillna(0).to_numpy(float)).max(axis=1)
    if rf.max() <= 0:
        return np.zeros(len(rs), dtype=bool)
    return rf > rel_tol * rf.max()


def median_spacing(coords: np.ndarray, tree: cKDTree | None = None) -> float:
    tree = tree or cKDTree(coords)
    d, _ = tree.query(coords, k=2)
    nn = d[:, 1]
    nn = nn[nn > 0]
    return float(np.median(nn)) if nn.size else 1.0


def find_hotspots(
    rs: ResultSet,
    field: str = "von_mises",
    percentile: float = 99.0,
    threshold: float | None = None,
    merge_factor: float = 3.0,
    k_neighbours: int = 8,
    max_spots: int = 10,
) -> list[HotSpot]:
    """Identifica y caracteriza las zonas críticas de ``field``.

    Requiere coordenadas. Si hay varios pasos, pásese antes el paso deseado
    (``rs.last_step()`` o ``rs.at_step(...)``).
    """
    if not rs.has_coords:
        raise ValueError("La detección de zonas críticas necesita coordenadas nodales.")
    if rs.is_multistep:
        raise ValueError("Seleccione un único paso antes de buscar zonas críticas.")
    values = rs.data[field].to_numpy(float)
    ok = np.isfinite(values)
    coords = rs.coords
    tree = cKDTree(coords[ok])
    idx_ok = np.flatnonzero(ok)
    h = median_spacing(coords[ok], tree)

    thr = threshold if threshold is not None else np.percentile(values[ok], percentile)
    sel = idx_ok[values[ok] >= thr]
    if sel.size == 0:
        return []

    sub_tree = cKDTree(coords[sel])
    pairs = sub_tree.query_pairs(r=merge_factor * h, output_type="ndarray")
    from scipy.sparse import coo_matrix

    m = len(sel)
    adj = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(m, m)) if len(pairs) else coo_matrix((m, m))
    n_comp, labels = connected_components(adj, directed=False)

    cons = constrained_mask(rs)
    cons_tree = cKDTree(coords[cons]) if cons.any() else None

    spots: list[HotSpot] = []
    for c in range(n_comp):
        members = sel[labels == c]
        i_pk = members[np.argmax(values[members])]
        peak = float(values[i_pk])
        k = min(k_neighbours + 1, ok.sum())
        dist, nb = tree.query(coords[i_pk], k=k)
        dist, nb = np.atleast_1d(dist)[1:], idx_ok[np.atleast_1d(nb)[1:]]
        nb_mean = float(np.mean(values[nb])) if nb.size else peak
        d_mean = float(np.mean(dist)) if dist.size else h
        drop = 1.0 - nb_mean / peak if peak != 0 else 0.0
        chi = (peak - nb_mean) / (peak * d_mean) if peak != 0 and d_mean > 0 else 0.0

        d_cons = None
        near = False
        if cons_tree is not None:
            d_cons = float(cons_tree.query(coords[i_pk])[0])
            near = d_cons <= 2.0 * d_mean

        flags = []
        if near:
            flags.append("Pico junto a un apoyo/restricción: probable singularidad por condición de contorno.")
        if len(members) <= 2 and drop > 0.3:
            flags.append("Pico aislado con caída brusca: posible singularidad (esquina viva, carga puntual) "
                         "o malla insuficiente.")
        elif drop > 0.3:
            flags.append("Gradiente elevado respecto a los nodos vecinos: conviene refinar la malla localmente.")

        spots.append(
            HotSpot(
                rank=0,
                field=field,
                peak=peak,
                id_peak=rs.data["id"].iloc[i_pk] if "id" in rs.data else int(i_pk),
                location=tuple(float(v) for v in coords[i_pk]),
                centroid=tuple(float(v) for v in coords[members].mean(axis=0)),
                n_nodes=int(len(members)),
                mesh_size=d_mean,
                neighbour_mean=nb_mean,
                drop=float(drop),
                chi=float(chi),
                near_constraint=near,
                distance_to_constraint=d_cons,
                isolated=len(members) <= 2,
                flags=flags,
            )
        )
    spots.sort(key=lambda s: s.peak, reverse=True)
    for r, s in enumerate(spots[:max_spots], start=1):
        s.rank = r
    return spots[:max_spots]


def hotspots_table(spots: list[HotSpot]) -> pd.DataFrame:
    """Tabla legible de zonas críticas para informes."""
    rows = []
    for s in spots:
        rows.append({
            "zona": s.rank,
            "pico": s.peak,
            "id pico": s.id_peak,
            "posición pico [mm]": "(" + ", ".join(f"{v:.4g}" for v in s.location) + ")",
            "nodos": s.n_nodes,
            "tamaño malla local [mm]": s.mesh_size,
            "caída a vecinos [%]": 100 * s.drop,
            "χ* [1/mm]": s.chi,
            "junto a apoyo": "sí" if s.near_constraint else "no",
            "sospechosa": "sí" if s.suspicious else "no",
        })
    return pd.DataFrame(rows)
