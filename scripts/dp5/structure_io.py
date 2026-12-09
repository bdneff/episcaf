"""Pure-Python + NumPy structure, epitope, and Appendix-A I/O for DP5 Round-1 tasks.

Handles RCSB mmCIF (`.cif` / `.cif.gz`) and legacy PDB (`.pdb` / `.pdb.gz`) inputs without
requiring `Bio.PDB` or `gemmi`, so it runs inside `~/RFD4-Proteina/.venv` on Gemini compute and
GPU nodes as well as locally.

Supports all PDB numbering edge cases present in `DP5_epiScafTasks.csv`:
  - Multi-character author chain IDs (e.g. `6ss2` `AAA:37-51;AAA:79-86;AAA:300`)
  - Insertion-coded island endpoints (e.g. `2wub` `A:60B-61`, `8fr6` `C:321A-327`) following
    `sabdb.R`'s rule (`sabdb_construction_report.pdf` p. 7)
  - Negative residue numbers (e.g. `4ypg` `C:-1-2`, `6phb` `E:-1-4`)
  - High-resolution alternate locations (deduplicated per `(chain, residue, atom_name)`)
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from episcaf_service.rfd4 import read as rfd4_read
from episcaf_service.rfd4 import topology
from episcaf_service.rfd4.config import PROTEIN_LENGTH

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
BACKBONE_ATOMS = ("N", "CA", "C", "O")
_PRIMARY_ALTLOCS = {"", ".", "?", "A", "1"}

_RES_TOK_RE = re.compile(r"^\s*(-?\d+)([A-Za-z]?)\s*$")
_ISLAND_SPEC_RE = re.compile(
    r"^\s*([A-Za-z0-9]+)\s*:\s*(-?\d+[A-Za-z]?)(?:\s*-\s*(-?\d+[A-Za-z]?))?\s*$"
)
_CIF_TOKEN_RE = re.compile(r"'([^']*)'|\"([^\"]*)\"|(\S+)")


@dataclass(frozen=True)
class ResToken:
    """Author residue identifier `(resseq, inscode)` (e.g. `(60, 'B')` or `(-1, '')`)."""
    num: int
    ins: str = ""

    def __str__(self) -> str:
        return f"{self.num}{self.ins}"


def parse_res_token(text: str) -> ResToken:
    m = _RES_TOK_RE.match(text)
    if not m:
        raise ValueError(f"cannot parse residue token {text!r}")
    return ResToken(num=int(m.group(1)), ins=m.group(2))


@dataclass(frozen=True)
class IslandSpec:
    """One DP5 epitope island `<chain>:<start>[-<end>]` in author numbering."""
    chain: str
    start: ResToken
    end: ResToken

    def expand_tokens(self) -> tuple[ResToken, ...]:
        """Expand an island span following `sabdb.R` (`sabdb_construction_report.pdf` p. 7).

        An island endpoint carrying an insertion code is kept as written and pure integer
        positions up to or after it are filled in (`A:60B-61` -> `60B, 61`; `C:321A-327` ->
        `321A, 322..327`). Same-integer letter ranges (`A:60A-60C`) expand across letters.
        """
        if self.end.num < self.start.num:
            raise ValueError(f"island {self} has end < start")
        if self.start == self.end:
            return (self.start,)
        if self.start.num == self.end.num:
            if not self.start.ins and self.end.ins:
                letters = [ResToken(self.start.num, "")] + [
                    ResToken(self.start.num, chr(c))
                    for c in range(ord("A"), ord(self.end.ins) + 1)
                ]
                return tuple(letters)
            if self.start.ins and self.end.ins and ord(self.end.ins) >= ord(self.start.ins):
                return tuple(
                    ResToken(self.start.num, chr(c))
                    for c in range(ord(self.start.ins), ord(self.end.ins) + 1)
                )
            raise ValueError(f"invalid same-number insertion span in {self}")

        out: list[ResToken] = [self.start]
        first_int = self.start.num + 1
        last_int = self.end.num if self.end.ins else (self.end.num - 1)
        for r in range(first_int, last_int + 1):
            out.append(ResToken(r, ""))
        out.append(self.end)
        return tuple(out)

    @property
    def nominal_length(self) -> int:
        return len(self.expand_tokens())

    def source_tag(self) -> str:
        """Left-hand side of a `tamarind.R` `motif_residue_map` entry (`<chain><start>-<end>`)."""
        return f"{self.chain}{self.start}-{self.end}"


def parse_dp5_epitope(epitope: str) -> tuple[IslandSpec, ...]:
    """Parse a semicolon-separated DP5 epitope spec into `IslandSpec` entries."""
    if not epitope or not epitope.strip():
        raise ValueError("empty epitope specification")
    out: list[IslandSpec] = []
    for raw in epitope.split(";"):
        tok = raw.strip()
        if not tok:
            continue
        m = _ISLAND_SPEC_RE.match(tok)
        if not m:
            raise ValueError(f"cannot parse DP5 epitope island {tok!r}")
        chain = m.group(1)
        start = parse_res_token(m.group(2))
        end = parse_res_token(m.group(3)) if m.group(3) is not None else start
        spec = IslandSpec(chain=chain, start=start, end=end)
        _ = spec.expand_tokens()  # validate ordering up front
        out.append(spec)
    if not out:
        raise ValueError(f"no islands parsed from {epitope!r}")
    return tuple(out)


@dataclass
class NativeAtom:
    chain: str
    res: ResToken
    comp: str
    name: str
    element: str
    xyz: tuple[float, float, float]
    entity_id: str = ""


class NativeStructure:
    """Heavy-atom Polymer `ATOM` records of a native antigen or antibody-antigen complex."""

    def __init__(self, atoms: list[NativeAtom]):
        self.atoms = atoms
        self.chains: tuple[str, ...] = tuple(dict.fromkeys(a.chain for a in atoms))
        self.entity_of_chain: dict[str, str] = {}
        self._res_order: dict[str, list[ResToken]] = {}
        self._by_res: dict[tuple[str, ResToken], list[NativeAtom]] = {}
        seen_res: set[tuple[str, ResToken]] = set()
        for a in atoms:
            if a.entity_id and a.chain not in self.entity_of_chain:
                self.entity_of_chain[a.chain] = a.entity_id
            key = (a.chain, a.res)
            self._by_res.setdefault(key, []).append(a)
            if key not in seen_res:
                seen_res.add(key)
                self._res_order.setdefault(a.chain, []).append(a.res)

    def chain_residues(self, chain: str) -> list[ResToken]:
        return list(self._res_order.get(chain, ()))

    def has_residue(self, chain: str, res: ResToken) -> bool:
        return (chain, res) in self._by_res

    def residue_atoms(self, chain: str, res: ResToken) -> list[NativeAtom]:
        return self._by_res.get((chain, res), [])

    def residue_backbone_xyz(self, chain: str, res: ResToken) -> np.ndarray | None:
        by_name = {a.name: a.xyz for a in self._by_res.get((chain, res), ())}
        if not all(n in by_name for n in BACKBONE_ATOMS):
            return None
        return np.array([by_name[n] for n in BACKBONE_ATOMS], dtype=float)

    def epitope_backbone_xyz(self, residues: list[tuple[str, ResToken]]) -> np.ndarray:
        blocks = []
        for ch, res in residues:
            bb = self.residue_backbone_xyz(ch, res)
            if bb is None:
                raise ValueError(f"missing backbone atom(s) on native residue {ch}:{res}")
            blocks.append(bb)
        return np.vstack(blocks) if blocks else np.empty((0, 3), dtype=float)

    def heavy_xyz(self, chains=None, residues: set[tuple[str, ResToken]] | None = None) -> np.ndarray:
        chain_set = None if chains is None else set(chains)
        pts = [
            a.xyz for a in self.atoms
            if (chain_set is None or a.chain in chain_set)
            and (residues is None or (a.chain, a.res) in residues)
        ]
        return np.array(pts, dtype=float) if pts else np.empty((0, 3), dtype=float)


def _open_text(path: str | Path):
    p = str(path)
    if p.lower().endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def _cif_tokens(line: str) -> list[str]:
    return [m.group(1) or m.group(2) or m.group(3) for m in _CIF_TOKEN_RE.finditer(line)]


def _is_hydrogen(element: str, atom_name: str) -> bool:
    el = element.strip().upper()
    if el:
        return el in ("H", "D")
    nm = atom_name.strip().upper()
    return nm.startswith("H") or (len(nm) >= 2 and nm[0].isdigit() and nm[1] == "H")


def read_mmcif(path: str | Path) -> NativeStructure:
    """Parse polymer heavy `ATOM` records (first model, altloc-deduped) from `.cif` / `.cif.gz`."""
    columns: list[str] = []
    in_atom_loop = False
    reading_rows = False
    n_cols = 0
    pending: list[str] = []

    kept: dict[tuple[str, ResToken, str], tuple[bool, int, NativeAtom]] = {}
    order_counter = 0
    first_model: str | None = None

    ix: dict[str, int] = {}

    def _finalize_headers():
        nonlocal n_cols, ix
        n_cols = len(columns)
        ix = {c: i for i, c in enumerate(columns)}
        for req in ("Cartn_x", "Cartn_y", "Cartn_z"):
            if req not in ix:
                raise ValueError(f"mmCIF {path} missing _atom_site.{req}")

    def _consume_row(r: list[str]):
        nonlocal first_model, order_counter
        grp = r[ix["group_PDB"]] if "group_PDB" in ix else "ATOM"
        if grp != "ATOM":
            return
        if "pdbx_PDB_model_num" in ix:
            mdl = r[ix["pdbx_PDB_model_num"]]
            if first_model is None:
                first_model = mdl
            elif mdl != first_model:
                return

        chain = r[ix["auth_asym_id"]] if "auth_asym_id" in ix else r[ix["label_asym_id"]]
        seq_raw = r[ix["auth_seq_id"]] if "auth_seq_id" in ix else r[ix["label_seq_id"]]
        try:
            res_num = int(seq_raw)
        except ValueError:
            return
        ins_raw = r[ix["pdbx_PDB_ins_code"]] if "pdbx_PDB_ins_code" in ix else ""
        ins = "" if ins_raw in (".", "?", "") else ins_raw
        res = ResToken(res_num, ins)

        name = r[ix["auth_atom_id"]] if "auth_atom_id" in ix else r[ix["label_atom_id"]]
        comp = r[ix["auth_comp_id"]] if "auth_comp_id" in ix else r[ix["label_comp_id"]]
        elem = r[ix["type_symbol"]] if "type_symbol" in ix else ""
        if elem in (".", "?"):
            elem = ""
        if _is_hydrogen(elem, name):
            return

        alt = r[ix["label_alt_id"]] if "label_alt_id" in ix else ""
        is_primary = alt in _PRIMARY_ALTLOCS
        entity_id = r[ix["label_entity_id"]] if "label_entity_id" in ix else ""
        if entity_id in (".", "?"):
            entity_id = ""

        xyz = (float(r[ix["Cartn_x"]]), float(r[ix["Cartn_y"]]), float(r[ix["Cartn_z"]]))
        atom = NativeAtom(
            chain=chain, res=res, comp=comp, name=name,
            element=(elem or name[:1]), xyz=xyz, entity_id=entity_id,
        )
        akey = (chain, res, name)
        prev = kept.get(akey)
        if prev is None:
            kept[akey] = (is_primary, order_counter, atom)
            order_counter += 1
        elif not prev[0] and is_primary:
            kept[akey] = (True, prev[1], atom)

    with _open_text(path) as fh:
        for raw_line in fh:
            s = raw_line.strip()
            if not s:
                continue
            if not in_atom_loop:
                if s.startswith("_atom_site."):
                    in_atom_loop = True
                    columns.append(s.split(".", 1)[1].split()[0])
                continue
            if not reading_rows:
                if s.startswith("_atom_site."):
                    columns.append(s.split(".", 1)[1].split()[0])
                    continue
                if s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                    break
                reading_rows = True
                _finalize_headers()
            if not pending and (s.startswith("#") or s.startswith("loop_") or s.startswith("_")):
                break
            if s.startswith("#"):
                continue
            pending.extend(_cif_tokens(s))
            while len(pending) >= n_cols:
                _consume_row(pending[:n_cols])
                pending = pending[n_cols:]

    if not kept:
        raise ValueError(f"no polymer ATOM records parsed from mmCIF {path}")
    ordered_atoms = [item[2] for item in sorted(kept.values(), key=lambda t: t[1])]
    return NativeStructure(ordered_atoms)


def read_pdb_fallback(path: str | Path) -> NativeStructure:
    """Parse legacy `.pdb` / `.pdb.gz` files (for local tests and single-char chain fixtures)."""
    kept: dict[tuple[str, ResToken, str], tuple[bool, int, NativeAtom]] = {}
    order_counter = 0
    in_first_model = True
    saw_atoms = False
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("ENDMDL") and saw_atoms:
                in_first_model = False
                continue
            if not in_first_model:
                continue
            if not line.startswith("ATOM  "):
                continue
            saw_atoms = True
            alt = line[16].strip()
            is_primary = alt in ("", "A", "1")
            name = line[12:16].strip()
            comp = line[17:20].strip()
            chain = line[21].strip() or "A"
            try:
                res_num = int(line[22:26])
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            ins = line[26].strip()
            elem = line[76:78].strip() if len(line) >= 78 else ""
            if _is_hydrogen(elem, name):
                continue
            res = ResToken(res_num, ins)
            atom = NativeAtom(
                chain=chain, res=res, comp=comp, name=name,
                element=(elem or name[:1]), xyz=xyz, entity_id="",
            )
            akey = (chain, res, name)
            prev = kept.get(akey)
            if prev is None:
                kept[akey] = (is_primary, order_counter, atom)
                order_counter += 1
            elif not prev[0] and is_primary:
                kept[akey] = (True, prev[1], atom)
    if not kept:
        raise ValueError(f"no ATOM records parsed from PDB {path}")
    ordered_atoms = [item[2] for item in sorted(kept.values(), key=lambda t: t[1])]
    return NativeStructure(ordered_atoms)


def read_native_structure(path: str | Path) -> NativeStructure:
    """Dispatch `.cif[.gz]` vs `.pdb[.gz]` into a `NativeStructure`."""
    low = str(path).lower()
    if low.endswith(".cif") or low.endswith(".cif.gz") or low.endswith(".mmcif") or low.endswith(".mmcif.gz"):
        return read_mmcif(path)
    return read_pdb_fallback(path)


def resolve_epitope_residues(
    struct: NativeStructure, islands: tuple[IslandSpec, ...]
) -> tuple[list[tuple[str, ResToken]], list[list[ResToken]]]:
    """Resolve `islands` against `struct` and verify every epitope residue has N, CA, C, O.

    Follows `sabdb.R`'s `expand_tokens()` rule first. If a negative-to-positive span (e.g. `-1-2`)
    omits residue `0` in crystallographic numbering, falls back to dropping unmodelled `0` when both
    endpoints exist cleanly. Raises `ValueError` if any required epitope residue or backbone atom is
    absent from `struct`.
    """
    flat: list[tuple[str, ResToken]] = []
    per_island: list[list[ResToken]] = []
    for isl in islands:
        expanded = list(isl.expand_tokens())
        if (isl.start.num < 0 < isl.end.num
                and ResToken(0, "") in expanded
                and not struct.has_residue(isl.chain, ResToken(0, ""))
                and struct.has_residue(isl.chain, isl.start)
                and struct.has_residue(isl.chain, isl.end)):
            expanded = [r for r in expanded if r != ResToken(0, "")]
        for r in expanded:
            if not struct.has_residue(isl.chain, r):
                raise ValueError(f"epitope residue {isl.chain}:{r} not found in structure")
            if struct.residue_backbone_xyz(isl.chain, r) is None:
                raise ValueError(f"epitope residue {isl.chain}:{r} missing N/CA/C/O backbone atoms")
        per_island.append(expanded)
        flat.extend((isl.chain, r) for r in expanded)
    return flat, per_island


def _count_close_pairs(a: np.ndarray, b: np.ndarray, cutoff: float) -> int:
    if len(a) == 0 or len(b) == 0:
        return 0
    c2 = cutoff * cutoff
    total = 0
    for i in range(0, len(a), 512):
        blk = a[i:i + 512]
        d2 = ((blk[:, None, :] - b[None, :, :]) ** 2).sum(axis=2)
        total += int((d2 <= c2).sum())
    return total


def detect_focal_antibody_chains(
    struct: NativeStructure,
    islands: tuple[IslandSpec, ...],
    epitope_residues: list[tuple[str, ResToken]],
    cutoff: float = 4.5,
    min_epi_contacts: int = 10,
    min_partner_contacts: int = 20,
) -> tuple[str, ...]:
    """Detect focal antibody chain(s) following `RFD4_pipeline_description.pdf` §1.4.

    1. Exclude epitope chains, and prefer excluding homo-oligomer copies sharing `label_entity_id`
       with any epitope chain so neighboring antigen subunits are not mistaken for the Fab.
    2. Primary candidates: non-antigen chains with `>= min_epi_contacts` heavy-atom pairs within
       `cutoff` (4.5 A) of the epitope heavy atoms.
    3. Partner rule: when a primary chain (e.g. VH) contacts the epitope and its Fab partner (VL)
       has `< 10` direct epitope contacts, include the single most tightly bound non-antigen chain
       if it shares `>= min_partner_contacts` (20) heavy-atom pairs within `cutoff` with the
       top primary chain.
    """
    epi_chains = {i.chain for i in islands}
    epi_entities = {
        struct.entity_of_chain[ch]
        for ch in epi_chains
        if ch in struct.entity_of_chain and struct.entity_of_chain[ch]
    }
    epi_xyz = struct.heavy_xyz(residues=set(epitope_residues))
    if len(epi_xyz) == 0:
        return ()

    non_epi_chains = [c for c in struct.chains if c not in epi_chains]
    non_ag_chains = [
        c for c in non_epi_chains
        if not (epi_entities and struct.entity_of_chain.get(c) in epi_entities)
    ]
    # Fall back to all non-epitope chains only if filtering by entity_id left zero contacting chains
    candidate_pools = [non_ag_chains, non_epi_chains] if non_ag_chains != non_epi_chains else [non_epi_chains]

    for pool in candidate_pools:
        if not pool:
            continue
        chain_xyz = {c: struct.heavy_xyz([c]) for c in pool}
        epi_contacts = {
            c: _count_close_pairs(chain_xyz[c], epi_xyz, cutoff)
            for c in pool if len(chain_xyz[c]) > 0
        }
        primaries = sorted(
            (c for c, cnt in epi_contacts.items() if cnt >= min_epi_contacts),
            key=lambda c: -epi_contacts[c],
        )
        if not primaries:
            continue
        top = primaries[0]
        # Find the single most tightly bound partner chain in `pool` to `top`
        best_partner = None
        best_linked = 0
        for other in pool:
            if other == top or other not in chain_xyz:
                continue
            linked = _count_close_pairs(chain_xyz[top], chain_xyz[other], cutoff)
            if linked > best_linked:
                best_linked = linked
                best_partner = other

        if len(primaries) == 1:
            if best_partner is not None and best_linked >= min_partner_contacts:
                return (top, best_partner)
            return (top,)

        # If >= 2 chains contact the epitope (e.g. both VH and VL, or multiple Fabs in asymmetric unit),
        # keep the focal Fab: `top` plus its linked partner (preferring one that also contacts epitope).
        if best_partner is not None and best_linked >= min_partner_contacts:
            return (top, best_partner)
        return tuple(primaries[:2])

    return ()


def _fmt_pdb_atom(serial: int, name: str, comp: str, chain1: str, resi: int,
                  xyz: tuple[float, float, float], elem: str) -> str:
    nm = name if len(name) == 4 else f" {name:<3s}"
    el = (elem.strip() or name.strip()[:1])[:2].rjust(2)
    return (
        f"ATOM  {serial:5d} {nm:4s} {comp:>3s} {chain1:1s}{resi:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {el:2s}"
    )


def write_compact_motif_pdb(
    struct: NativeStructure,
    islands: tuple[IslandSpec, ...],
    per_island_residues: list[list[ResToken]],
    out_path: str | Path,
    gap: int = 9,
    chain: str = "A",
) -> tuple[topology.Island, ...]:
    """Write a clean single-chain PDB containing ONLY the resolved epitope residues.

    Renumbered from 1 on `chain` ('A') with `gap` (9) empty residue numbers between islands so RFD4
    treats multi-chain, negative, or insertion-coded motifs uniformly without non-epitope atom
    failures. Returns the matching compact `tuple[topology.Island, ...]`.
    """
    raw_islands = tuple(
        topology.Island(chain=chain, start=1, end=len(res_list))
        for res_list in per_island_residues
    )
    compact = topology.compact_islands(raw_islands, gap=gap, chain=chain)
    lines: list[str] = []
    serial = 1
    for isl_spec, res_list, c_isl in zip(islands, per_island_residues, compact):
        for offset, rtok in enumerate(res_list):
            new_resi = c_isl.start + offset
            for atom in struct.residue_atoms(isl_spec.chain, rtok):
                lines.append(_fmt_pdb_atom(
                    serial, atom.name, atom.comp, chain[0], new_resi, atom.xyz, atom.element,
                ))
                serial += 1
    lines.append("TER")
    lines.append("END")
    Path(out_path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return compact


def build_aom_inputs(
    struct: NativeStructure,
    islands: tuple[IslandSpec, ...],
    per_island_residues: list[list[ResToken]],
) -> tuple[list[tuple[str, str, int, float, float, float]], list[tuple[str, int, int]]]:
    """Build `(antigen_atoms, ordinal_islands)` for `episcaf_analysis.aomclash.score.build_target`.

    Assigns consecutive 1-based ordinal residue IDs along each epitope chain so negative numbers,
    insertion codes (`60B`, `321A`), and multi-character chain IDs (`AAA`) map cleanly without
    integer collisions.
    """
    epi_chains = list(dict.fromkeys(i.chain for i in islands))
    ord_map: dict[tuple[str, ResToken], int] = {}
    for ch in epi_chains:
        for idx, rtok in enumerate(struct.chain_residues(ch), 1):
            ord_map[(ch, rtok)] = idx

    antigen_atoms: list[tuple[str, str, int, float, float, float]] = []
    for a in struct.atoms:
        if a.chain not in ord_map and (a.chain, a.res) not in ord_map:
            if a.chain not in epi_chains:
                continue
        oid = ord_map.get((a.chain, a.res))
        if oid is None:
            continue
        antigen_atoms.append((a.name, a.chain, oid, a.xyz[0], a.xyz[1], a.xyz[2]))

    ordinal_islands: list[tuple[str, int, int]] = []
    for isl, res_list in zip(islands, per_island_residues):
        oids = [ord_map[(isl.chain, r)] for r in res_list]
        # Group into contiguous ordinal spans (normally 1 span per island)
        span_start = span_prev = oids[0]
        for oid in oids[1:]:
            if oid == span_prev + 1:
                span_prev = oid
            else:
                ordinal_islands.append((isl.chain, span_start, span_prev))
                span_start = span_prev = oid
        ordinal_islands.append((isl.chain, span_start, span_prev))

    return antigen_atoms, ordinal_islands


def build_aom_target(
    struct: NativeStructure,
    islands: tuple[IslandSpec, ...],
    per_island_residues: list[list[ResToken]],
    pdb_id: str,
    aom_map_path: str | None = None,
):
    """Build AOMclash `Target` on epitope chain(s), falling back to full oligomer antigen context."""
    from episcaf_analysis.aomclash import score as aom_score

    mpath = aom_map_path or aom_score.DEFAULT_MAP
    ag_atoms, ord_islands = build_aom_inputs(struct, islands, per_island_residues)
    tgt = aom_score.build_target(
        ag_atoms, ord_islands, map_path=mpath, exclude_pdb=pdb_id.lower(),
    )
    if tgt is not None:
        return tgt

    primary_chain = islands[0].chain
    epi_chains = {i.chain for i in islands}
    extra_atoms: list[tuple[str, str, int, float, float, float]] = []
    sentinel = -1
    last_key = None
    for a in struct.atoms:
        if a.chain in epi_chains:
            continue
        rkey = (a.chain, a.res)
        if rkey != last_key:
            sentinel -= 1
            last_key = rkey
        extra_atoms.append((a.name, primary_chain, sentinel, a.xyz[0], a.xyz[1], a.xyz[2]))
    if extra_atoms:
        return aom_score.build_target(
            ag_atoms + extra_atoms, ord_islands, map_path=mpath, exclude_pdb=pdb_id.lower(),
        )
    return None


@dataclass
class ValidatedDesign:
    """Parsed RFD4 design validated against the DP5 epitope layout (`BadResidueMap` checks passed)."""
    design: rfd4_read.RFD4Design
    sequence: str
    motif_residue_map: str
    epitope_positions_1based: list[int]      # length E, in native epitope residue order
    epitope_seq_ids_ordered: list[int]       # length E, in native epitope residue order (design.seq_id space)
    epitope_spans_1based: str                # semicolon-separated 1-based spans in native island order
    design_epitope_bb: np.ndarray            # (4*E, 3) N,CA,C,O in native epitope residue order
    aom_atoms: list[tuple[str, str, int, float, float, float]]
    scaffold_segments: list[int]


def validate_and_extract_design(
    design: rfd4_read.RFD4Design,
    struct: NativeStructure,
    islands: tuple[IslandSpec, ...],
    per_island_residues: list[list[ResToken]],
    epitope_residues: list[tuple[str, ResToken]],
    protein_length: int = PROTEIN_LENGTH,
) -> ValidatedDesign:
    """Validate an RFD4 CIF design and extract its exact layout, coordinates, and Appendix-A map.

    Raises `topology.BadResidueMap` if:
      - total residue length != `protein_length` (103),
      - mapped motif residue count != total native epitope length,
      - any island is split, reversed, or lacks N, CA, C, O backbone atoms, or
      - the grafted epitope amino-acid sequence disagrees with the native structure.
    """
    seq_ids = design.seq_ids
    if len(seq_ids) != protein_length:
        raise topology.BadResidueMap(
            f"design length {len(seq_ids)} != expected {protein_length}"
        )
    n_epi = len(epitope_residues)
    if len(design.native_of) != n_epi:
        raise topology.BadResidueMap(
            f"design mapped {len(design.native_of)} motif residues != expected {n_epi}"
        )
    src_numbers = sorted({rn for _ch, rn in design.native_of.values()})
    if len(src_numbers) != n_epi:
        raise topology.BadResidueMap("duplicate source residue mapping in RFD4 CIF")

    inv_src = {rn: sid for sid, (_ch, rn) in design.native_of.items()}
    ordinal_1based = {sid: idx + 1 for idx, sid in enumerate(seq_ids)}

    epi_seq_ids_ordered = [inv_src[rn] for rn in src_numbers]
    epi_pos_1based = [ordinal_1based[sid] for sid in epi_seq_ids_ordered]

    # Check per-island contiguity and build motif_residue_map
    map_parts: list[str] = []
    span_parts: list[str] = []
    dest_spans: list[tuple[int, int]] = []
    offset = 0
    for isl, res_list in zip(islands, per_island_residues):
        L = len(res_list)
        isl_pos = epi_pos_1based[offset:offset + L]
        expected_run = list(range(isl_pos[0], isl_pos[0] + L))
        if isl_pos != expected_run:
            raise topology.BadResidueMap(
                f"island {isl.source_tag()} split or non-contiguous in design: {isl_pos}"
            )
        dst_a, dst_b = isl_pos[0], isl_pos[-1]
        if dst_a < 1 or dst_b > protein_length:
            raise topology.BadResidueMap(f"island destination A{dst_a}-{dst_b} out of bounds")
        map_parts.append(f"{isl.source_tag()}>A{dst_a}-{dst_b}")
        span_parts.append(f"{dst_a}-{dst_b}")
        dest_spans.append((dst_a, dst_b))
        offset += L

    # Check no overlapping islands and derive scaffold gap lengths in layout order
    dest_sorted = sorted(dest_spans, key=lambda ab: ab[0])
    segs: list[int] = []
    cursor = 0
    for a, b in dest_sorted:
        if a <= cursor:
            raise topology.BadResidueMap(f"overlapping motif islands in design: {dest_sorted}")
        if a - cursor - 1 > 0:
            segs.append(a - cursor - 1)
        cursor = b
    if protein_length - cursor > 0:
        segs.append(protein_length - cursor)

    # Check sequence identity on epitope residues and 4-atom backbone completeness
    seq = design.sequence
    bb_blocks: list[np.ndarray] = []
    for (n_ch, n_res), sid, pos1 in zip(epitope_residues, epi_seq_ids_ordered, epi_pos_1based):
        nat_atoms = struct.residue_atoms(n_ch, n_res)
        nat_aa = AA3_TO_1.get(nat_atoms[0].comp, "X") if nat_atoms else "X"
        des_aa = seq[pos1 - 1]
        if nat_aa != "X" and des_aa != nat_aa:
            raise topology.BadResidueMap(
                f"motif sequence mismatch at {n_ch}:{n_res} -> design pos {pos1}: "
                f"design={des_aa} vs native={nat_aa}"
            )
        bb = design.backbone_xyz([sid])
        if bb.shape != (4, 3):
            raise topology.BadResidueMap(
                f"design motif residue at pos {pos1} has {len(bb)} backbone atoms (want 4)"
            )
        bb_blocks.append(bb)

    aom_atoms = [
        (a.name, "A", ordinal_1based[a.seq_id], float(a.xyz[0]), float(a.xyz[1]), float(a.xyz[2]))
        for a in design.atoms
        if a.element.upper() != "H"
    ]

    return ValidatedDesign(
        design=design,
        sequence=seq,
        motif_residue_map=";".join(map_parts),
        epitope_positions_1based=epi_pos_1based,
        epitope_seq_ids_ordered=epi_seq_ids_ordered,
        epitope_spans_1based=";".join(span_parts),
        design_epitope_bb=np.vstack(bb_blocks),
        aom_atoms=aom_atoms,
        scaffold_segments=(segs or [1]),
    )


def write_appendix_a_pdb(design: rfd4_read.RFD4Design, out_path: str | Path) -> None:
    """Write `config_epitope_scaffold_0_model_<k>.pdb` (chain A, residues 1..103 in sequence order)."""
    ordinal_1based = {sid: idx + 1 for idx, sid in enumerate(design.seq_ids)}
    lines: list[str] = []
    for serial, atom in enumerate(design.atoms, 1):
        lines.append(_fmt_pdb_atom(
            serial, atom.name, atom.comp, "A", ordinal_1based[atom.seq_id], atom.xyz, atom.element,
        ))
    lines.append("TER")
    lines.append("END")
    Path(out_path).write_text("\n".join(lines) + "\n", encoding="utf-8")
