"""Reconocimiento automático de columnas.

Cada programa MEF exporta sus tablas con nombres distintos
(``Equivalent (von-Mises) Stress (MPa)`` en ANSYS, ``S.Mises`` en Abaqus,
``VON: von Mises Stress`` en SolidWorks...). Este módulo traduce esas
cabeceras a los nombres canónicos de :mod:`fea_results.model` y extrae la
unidad cuando aparece entre paréntesis o corchetes.

Si una columna no se reconoce, se conserva con un nombre "limpio" y puede
asignarse manualmente mediante ``column_map`` en :func:`fea_results.readers.load`.
"""

from __future__ import annotations

import re
import unicodedata

# Orden importante: la primera coincidencia gana. Los patrones se aplican
# sobre el nombre normalizado (minúsculas, sin acentos, sin unidades y con
# cualquier signo de puntuación sustituido por un espacio).
ALIASES: list[tuple[str, list[str]]] = [
    ("id", [r"^(node|nodo|element|elemento|elem)?\s*(number|numero|id|label|num|no|n)$",
            r"^(nid|eid|nodeid|elementid|nodes|node|nodo|element|elemento)$",
            r"^(entity|grid|node|element)\s*(id|number)$"]),
    ("step", [r"^(load\s*)?(step|paso|substep|increment|incremento|frame|set)(\s*(number|no|id))?$"]),
    ("time", [r"^(time|tiempo|step time|total time)$"]),
    ("int_pt", [r"^int(egration)?\s*(pt|point)s?$"]),
    ("volume", [r"^(element\s*)?(volume|volumen|evol|ivol)$"]),
    ("x", [r"^(x|x\s*(location|loc|coord|coordinate|coordenada)s?|(coord|coordinate|coordenada)\s*x|(coord\s*)?coor1|x0)$"]),
    ("y", [r"^(y|y\s*(location|loc|coord|coordinate|coordenada)s?|(coord|coordinate|coordenada)\s*y|(coord\s*)?coor2|y0)$"]),
    ("z", [r"^(z|z\s*(location|loc|coord|coordinate|coordenada)s?|(coord|coordinate|coordenada)\s*z|(coord\s*)?coor3|z0)$"]),
    # Tensiones equivalentes y principales
    ("von_mises", [r"mises", r"^(seqv|vm|svm|von|equivalent stress|tension equivalente|eqv stress)$",
                   r"^equivalent\s*(\(|$)"]),
    ("tresca", [r"tresca", r"stress intensity", r"^(sint|int)$"]),
    ("s1", [r"max(imum)?\s*principal(\s*stress)?$", r"^(s1|p1|sigma1|principal 1|1st principal|first principal)"
            r"(\s*stress)?$", r"^s max principal$"]),
    ("s2", [r"^(mid|middle|intermediate)\s*principal(\s*stress)?$", r"^(s2|p2|sigma2|principal 2|2nd principal)(\s*stress)?$",
            r"^s mid principal$"]),
    ("s3", [r"min(imum)?\s*principal(\s*stress)?$", r"^(s3|p3|sigma3|principal 3|3rd principal)(\s*stress)?$",
            r"^s min principal$"]),
    ("pressure", [r"^(s\s*)?(pressure|hydrostatic|presion hidrostatica)(\s*stress)?$"]),
    # Componentes del tensor
    ("sxx", [r"^(s\s*)?(sx|sxx|s11|sigmax|sigma xx)$", r"normal stress\s*(x|xx)$", r"^x\s*normal\s*stress$"]),
    ("syy", [r"^(s\s*)?(sy|syy|s22|sigmay|sigma yy)$", r"normal stress\s*(y|yy)$", r"^y\s*normal\s*stress$"]),
    ("szz", [r"^(s\s*)?(sz|szz|s33|sigmaz|sigma zz)$", r"normal stress\s*(z|zz)$", r"^z\s*normal\s*stress$"]),
    ("sxy", [r"^(s\s*)?(sxy|s12|txy|tauxy)$", r"shear stress\s*xy$", r"^xy\s*shear\s*stress$"]),
    ("syz", [r"^(s\s*)?(syz|s23|tyz|tauyz)$", r"shear stress\s*yz$", r"^yz\s*shear\s*stress$"]),
    ("sxz", [r"^(s\s*)?(sxz|szx|s13|txz|tzx|tauxz)$", r"shear stress\s*(xz|zx)$", r"^(xz|zx)\s*shear\s*stress$"]),
    # Desplazamientos
    ("u", [r"total deformation", r"^(u|usum|ures|urestotal|disp|displacement)$", r"^u\s*magnitude$",
           r"^(total|resultant)\s*displacement$", r"^desplazamiento total$", r"^u total$"]),
    ("ux", [r"^(u\s*)?(ux|u1|dx|d1)$", r"(directional deformation|displacement)\s*x$", r"^x\s*(displacement|deformation)$"]),
    ("uy", [r"^(u\s*)?(uy|u2|dy|d2)$", r"(directional deformation|displacement)\s*y$", r"^y\s*(displacement|deformation)$"]),
    ("uz", [r"^(u\s*)?(uz|u3|dz|d3)$", r"(directional deformation|displacement)\s*z$", r"^z\s*(displacement|deformation)$"]),
    # Reacciones
    ("rfx", [r"^(rf\s*)?(rfx|rf1|fx|reaction x|reaction force x)$", r"^force reaction\s*x$"]),
    ("rfy", [r"^(rf\s*)?(rfy|rf2|fy|reaction y|reaction force y)$", r"^force reaction\s*y$"]),
    ("rfz", [r"^(rf\s*)?(rfz|rf3|fz|reaction z|reaction force z)$", r"^force reaction\s*z$"]),
    ("rf", [r"^(rfres|rf magnitude|rf resultant|resultant reaction( force)?|reaction force( magnitude)?)$"]),
    # Deformaciones y temperatura
    ("peeq", [r"^peeq$", r"equivalent plastic strain", r"^eppleqv$"]),
    ("eqv_strain", [r"equivalent\s*(elastic|total)?\s*strain", r"^(epeleqv|epeqv|e mises|estrn)$"]),
    ("temperature", [r"^(temp|temperature|temperatura|nt11|nt)$"]),
]

_COMPILED = [(canon, [re.compile(p) for p in pats]) for canon, pats in ALIASES]

_UNIT_RE = re.compile(r"[\(\[]\s*([^\)\]]+?)\s*[\)\]]\s*$")


def strip_accents(text: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFD", text) if unicodedata.category(c) != "Mn")


def split_unit(header: str) -> tuple[str, str | None]:
    """Separa ``"Equivalent Stress (MPa)"`` → ``("Equivalent Stress", "MPa")``."""
    header = str(header).strip()
    m = _UNIT_RE.search(header)
    if m:
        return header[: m.start()].strip(), m.group(1).strip()
    return header, None


def normalize_name(name: str) -> str:
    """Minúsculas, sin acentos, sin sufijos de Abaqus (``@Loc 1``), sin puntuación."""
    s = strip_accents(str(name)).lower()
    s = re.sub(r"@\s*loc\s*\d+", " ", s)
    s = s.replace("von-mises", "von mises")
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def match_column(header: str) -> tuple[str | None, str | None]:
    """Devuelve (nombre canónico o None, unidad o None) para una cabecera.

    Cabeceras del tipo ``"CÓDIGO: descripción"`` (SOLIDWORKS: ``VON: von Mises
    Stress``; HyperView: ``Contour(Stress): vonMises``) se prueban primero por
    el código, luego por la descripción y por último completas.
    """
    base, unit = split_unit(header)
    candidates = [base]
    if ":" in base:
        head, _, tail = base.partition(":")
        candidates = [head, tail, base]
    for cand in candidates:
        norm = normalize_name(cand)
        if not norm:
            continue
        for canon, pats in _COMPILED:
            if any(p.search(norm) for p in pats):
                return canon, unit
    return None, unit


def classify_unit(unit: str | None) -> str | None:
    """Clasifica una unidad como 'stress', 'length', 'force' o None."""
    from fea_results.model import FORCE_UNITS, LENGTH_UNITS, STRESS_UNITS

    if not unit:
        return None
    key = unit.strip().lower().replace(" ", "").replace("²", "2")
    if key in STRESS_UNITS:
        return "stress"
    if key in LENGTH_UNITS:
        return "length"
    if key in FORCE_UNITS:
        return "force"
    return None
