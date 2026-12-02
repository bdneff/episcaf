"""Build the RFD4-Proteina input and drive `rfd4-generate`.

The input is a YAML condition spec (RFD4 compiles it to an annotated CIF). For our unindexed
multi-island motif scaffolding we mirror the pattern that the quickstart binder spec uses and that
we confirmed runs on Gemini:

    <name>:
      input: <single-chain antigen structure>
      contig: "E0:g0-g0, <island0>, E1:g1-g1, <island1>, ..., E_n:gn-gn"
      conditions:
        C_CRDGRP: {1: [<island backbone atoms>...]}   # hold the epitope's internal geometry as ONE
                                                       #   rigid group -> native inter-island
                                                       #   arrangement preserved, placement free (unindexed)
        C_SEQ:    {true: [<island residues>...]}       # keep the native epitope sequence

`contig` crops the input to just the epitope islands (preserved segments) and inserts the scaffold
as fixed-length expandable segments (E0..En), total length = PROTEIN_LENGTH. RFD4 honours the total
and, because the motif is unindexed, chooses the islands' placement; the output CIF's per-residue
provenance records where each landed (parsed by the ingest step).

Emitted by hand (no PyYAML dep) because the spec needs bare YAML booleans/ints as mapping keys
(`true:`, `1:`), which JSON cannot express. INGEST (parsing the generated CIF back into
coords+sequence+epitope positions) is a TODO pinned to a real motif run's output layout.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from episcaf_service.rfd4.config import DEFAULT, PROTEIN_LENGTH, GenerationConfig
from episcaf_service.rfd4.topology import Island, Topology, compact_islands, parse_islands, plan_topology

_CIF_SUFFIXES = (".cif", ".bcif", ".cif.gz", ".bcif.gz", ".cif.zst", ".bcif.zst")


def ensure_cif(path, out_dir=None) -> str:
    """RFD4 only reads CIF/BinaryCIF. Return `path` if it's already CIF, else convert a PDB to CIF
    via atomworks (lazy import — present in the RFD4 venv; keeps this module numpy-only elsewhere)."""
    p = str(path)
    if any(p.lower().endswith(s) for s in _CIF_SUFFIXES):
        return p
    from atomworks.io import parse
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    try:
        from rfproteina.utils.parse_presets import RCSB_WITH_METALS
        parsed = parse(p, config=RCSB_WITH_METALS)
    except Exception:
        parsed = parse(p)
    aa = as_atom_array_plus(parsed["assemblies"]["1"][0])
    out = Path(out_dir or Path(p).parent) / (Path(p).stem + ".cif")
    out.parent.mkdir(parents=True, exist_ok=True)
    to_cif_file(aa, str(out))
    return str(out)


def _residue_range(island: Island) -> str:
    return f"[{island.start}]" if island.length == 1 else f"[{island.start}-{island.end}]"


def residue_select(island: Island) -> str:
    """AtomWorks selection for a whole island: sel('<chain>/*/<range>')."""
    return f"sel('{island.chain}/*/{_residue_range(island)}')"


def backbone_select(island: Island) -> str:
    """AtomWorks selection for an island's backbone atoms: sel('<chain>/*/<range>/[N,CA,C,O]')."""
    return f"sel('{island.chain}/*/{_residue_range(island)}/[N,CA,C,O]')"


def contig_string(topology: Topology) -> str:
    """Interleave fixed-length expandable scaffold segments with the preserved epitope islands."""
    segs = topology.scaffold_segments
    islands = topology.islands
    tokens: list[str] = []
    for i, island in enumerate(islands):
        g = segs[i]
        tokens.append(f"E{i}:{g}-{g}")
        rng = f"{island.start}-{island.end}" if island.length > 1 else f"{island.start}"
        tokens.append(f"{island.chain}{rng}")
    g = segs[-1]
    tokens.append(f"E{len(islands)}:{g}-{g}")
    return ", ".join(tokens)


@dataclass
class ConditionSpec:
    name: str
    input_path: str
    contig: str
    crdgrp: dict            # {group_id(int): [select_str, ...]}
    seq_fixed: list         # [select_str, ...] held under C_SEQ true  (empty -> omit C_SEQ)


def write_compact_antigen(native_pdb_path, islands, out_path, gap: int = 9, chain: str = "A"):
    """Write a single-chain antigen holding ONLY the epitope residues, renumbered from 1 with `gap`
    residues between islands (topology.compact_islands). Side chains are kept — RFD4 needs the motif's
    full atoms. Returns the compact Island list. Used when the native epitope spans several chains or
    has very high residue numbers; the native structure is still used unchanged for clash/RMSD."""
    islands = parse_islands(islands) if isinstance(islands, str) else tuple(islands)
    compact = compact_islands(islands, gap, chain)
    remap = {}                                   # (orig_chain, orig_resnum) -> compact_resnum
    for isl, cisl in zip(islands, compact):
        for off, rn in enumerate(range(isl.start, isl.end + 1)):
            remap[(isl.chain, rn)] = cisl.start + off
    out_lines = []
    for ln in Path(native_pdb_path).read_text().splitlines():
        if ln[:6] not in ("ATOM  ", "HETATM"):
            continue
        try:
            key = (ln[21], int(ln[22:26]))
        except ValueError:
            continue
        if key not in remap:
            continue
        out_lines.append(ln[:21] + chain + "%4d" % remap[key] + ln[26:])   # cols 22 (chain) + 23-26 (resSeq)
    Path(out_path).write_text("\n".join(out_lines) + "\nEND\n")
    return compact


def condition_spec(antigen_input: str, epitope, cfg: GenerationConfig = DEFAULT.generation,
                   protein_length: int | None = None, name: str = "scaffold") -> ConditionSpec:
    """Build the motif-scaffolding condition spec for an antigen file + epitope islands."""
    top = epitope if isinstance(epitope, Topology) else plan_topology(epitope, protein_length or PROTEIN_LENGTH)
    islands = top.islands
    crdgrp = {1: [backbone_select(i) for i in islands]} if cfg.unindex_motif else {}
    # indexed fallback would fix absolute backbone coords instead; unindex is the default/validated path.
    seq_fixed = [residue_select(i) for i in islands] if cfg.fix_motif_sequence else []
    return ConditionSpec(name=name, input_path=antigen_input, contig=contig_string(top),
                         crdgrp=crdgrp, seq_fixed=seq_fixed)


def _yaml_key(k) -> str:
    if isinstance(k, bool):          # bool before int: True/False are ints in Python
        return "true" if k else "false"
    if isinstance(k, int):
        return str(k)
    return str(k)


def to_yaml(spec: ConditionSpec) -> str:
    """Emit the condition spec as YAML with bare boolean/int mapping keys."""
    lines = [f"{spec.name}:",
             f"  input: {spec.input_path}",
             f'  contig: "{spec.contig}"',
             "  conditions:"]
    if spec.crdgrp:
        lines.append("    C_CRDGRP:")
        for gid, selects in spec.crdgrp.items():
            lines.append(f"      {_yaml_key(gid)}:")
            for sel in selects:
                lines.append(f'        - select: "{sel}"')
    if spec.seq_fixed:
        lines.append("    C_SEQ:")
        lines.append(f"      {_yaml_key(True)}:")
        for sel in spec.seq_fixed:
            lines.append(f'        - select: "{sel}"')
    return "\n".join(lines) + "\n"


def write_spec(spec: ConditionSpec, path) -> str:
    text = to_yaml(spec)
    with open(path, "w") as fh:
        fh.write(text)
    return text


def generate_argv(spec_path: str, out_dir: str, num_replicates: int,
                  hf_ckpt: str = "nvidia/RFD4-Proteina", drop_metrics: bool = True) -> list[str]:
    """The `rfd4-generate` command (metrics off; we score with AF2 ourselves).

    TODO: map GenerationConfig.sampling_effort (thinking_*) onto RFD4's recycle_strategy preset
    (cookbook uses e.g. recycle_strategy=high/front_loaded) once confirmed against a real run.
    """
    argv = ["rfd4-generate", f"inputs={spec_path}", f"out_dir={out_dir}",
            f"num_replicates={num_replicates}", f"hf_ckpt_path={hf_ckpt}"]
    if drop_metrics:
        argv.append("~metrics")
    return argv


# --------------------------------------------------------------------------------------------------
# PARTIAL-DIFFUSION CHILD GENERATION  (phase-3 round loop; the one cluster-only seam, FLAGGED)
# --------------------------------------------------------------------------------------------------
def write_partial_diffusion_spec(parent_cif: str, path, name: str = "refine") -> str:
    """Write the inputs spec for a partial-diffusion child: re-noise a parent design in place.

    RFD4-Proteina re-applies the parent's own conditioning (the held epitope) when the input is its
    annotated generated CIF and `input_as_annotated_cif: true` — so no contig/condition rebuild is
    needed, the epitope stays where the parent put it (RFD4-Proteina cookbook, "Partial diffusion").
    """
    text = f"{name}:\n  input: {parent_cif}\n  input_as_annotated_cif: true\n"
    with open(path, "w") as fh:
        fh.write(text)
    return text


def partial_diffusion_argv(spec_path: str, out_dir: str, num_replicates: int, noise: float,
                           hf_ckpt: str = "nvidia/RFD4-Proteina", drop_metrics: bool = True) -> list[str]:
    """The `rfd4-generate` command for ONE partial-diffusion child batch off a winning design.

    A child re-noises a seed's design part-way and denoises again with the epitope held in place —
    John §1.2 "Child job" (partialMode/noiseLevel) and §2.3. `spec_path` is a partial-diffusion inputs
    spec (write_partial_diffusion_spec) whose `input` is the seed's annotated `*_generated.cif`; the
    epitope conditioning rides along, so the child inherits the parent's layout and the scorer maps it
    the same way.

    Interface confirmed against the RFD4-Proteina source + cookbook (docs/how-to/cookbook.md,
    "Partial diffusion"; search/vanilla.resolve_partial_t) AND validated end-to-end on a Gemini A100
    (rfd4_partial_smoke.sbatch: a de-novo design re-noised into two children): the noise knob is
    `generation.args.partial_trajectory_fraction_steps` — John's noiseLevel, a FRACTION in (0, 1] of
    the trajectory to re-run (§1.3: 0.3 / 0.5 / 0.8; larger drifts further, 1.0 regenerates).
    """
    argv = ["rfd4-generate", f"inputs={spec_path}", f"out_dir={out_dir}",
            f"num_replicates={num_replicates}", f"hf_ckpt_path={hf_ckpt}",
            f"generation.args.partial_trajectory_fraction_steps={noise}"]
    if drop_metrics:
        argv.append("~metrics")
    return argv
