"""Candidate-pool construction: who gets into the atlas at all.

Three defects this module exists to fix, all in the same fifteen lines of the
old ``prefilter_and_prepare``.

**1. Curated seeds were silently truncated.** The pool ended with
``return res[:30]`` — a hard cap per therapeutic area, applied after sorting by
a preliminary score, with no exemption for hand-curated seeds. Of 63 curated
seed symbols, 26 never reached the output: BTK, SMARCA2, IRAK4, STAT6, CDK2,
KAT6A, BCL2L1, SYK, RORC, STING1, PTK2, AURKA and others. Each had been named
deliberately and fetched with its own network round trip, then dropped without a
count or a warning. BTK has three Phase 3 degrader trials and was absent from a
targeted-degradation atlas. Seeds are now never cut; the cap applies only to
discovered candidates, and anything dropped is reported.

**2. The cut selected for disease association, not degradability.** The old
preliminary score was::

    0.35 * disease_association + 0.25 * genetics
    + 0.20 * (seed or direction-of-effect) + 0.20 * (any degrader handle at all)

Sixty per cent of it was "how strongly is this gene linked to the disease",
and the degradability term was binary. A top-30 cut on that score returns the
most disease-associated genes, which is how 18 PDE family members and 6
sarcomere proteins entered a degrader atlas: every PDE is annotated to
cardiovascular disease. Disease association is now a *gate* (you must be
associated to be eligible) and degradability is what ranks the cut.

**3. One family could eat the quota.** A family cap stops a paralogue set from
crowding out everything else. It applies only to discovered candidates, never
to seeds, and the families are listed explicitly rather than inferred from a
name prefix, so unrelated genes can never be silently merged.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence

#: Discovered (non-seed) candidates kept per therapeutic area, after ranking by
#: degradability. Seeds are additional and are never subject to this.
DISCOVERED_CAP = 25

#: At most this many discovered members of one family per therapeutic area.
FAMILY_CAP = 4

#: Explicit paralogue families that flooded the v4 pool. Listed rather than
#: derived from a name prefix: a prefix rule would merge TNNC1/TNNI3/TNNT2 badly
#: or split them wrongly, and a silent mis-merge is worse than an incomplete map.
FAMILIES: Mapping[str, tuple[str, ...]] = {
    "phosphodiesterase": (
        "PDE1A", "PDE1B", "PDE1C", "PDE2A", "PDE3A", "PDE3B", "PDE4A", "PDE4B",
        "PDE4C", "PDE4D", "PDE5A", "PDE6A", "PDE6B", "PDE6C", "PDE6D", "PDE6G",
        "PDE6H", "PDE7A", "PDE7B", "PDE8A", "PDE8B", "PDE9A", "PDE10A", "PDE11A",
    ),
    "sarcomere": (
        "MYH6", "MYH7", "MYL2", "MYL3", "MYBPC3", "TNNC1", "TNNI3", "TNNT2",
        "TPM1", "ACTC1",
    ),
    "voltage-gated channel": (
        "CACNA1C", "CACNA1G", "CACNA1A", "CACNA1S", "KCNC3", "KCND3", "KCNH2",
        "KCNJ2", "KCNQ1", "KCNQ2", "KCNQ4", "SCN5A", "SCN9A", "SCN10A",
    ),
    "tubulin": ("TUBA4A", "TUBB4A", "TUBB3", "TUBA1A"),
}

_FAMILY_OF: dict[str, str] = {
    symbol: family for family, members in FAMILIES.items() for symbol in members
}


#: Targets this repository has already committed to in public, per therapeutic
#: area: anything it has published a dossier on, or shipped at rank <=5 in a
#: release. They are curated decisions, so they belong in the seed set for the
#: same reason the hand-written seeds do -- rebuilding the pool on degradability
#: dropped ERBB3 (dossier 2), IL6R (autoimmunity #1) and CD80 (autoimmunity #5)
#: without a word, which is the defect this module was written to fix,
#: reappearing one layer up.
#:
#: Keyed by area, not global: a commitment was made *for an indication*. A first
#: version of this seeded every area from one flat list, which pushed MASH's
#: CCR2 and GCGR into oncology and grew the pool by a third with cross-area
#: noise. ERBB3 is an oncology commitment; it is not a CNS one.
PUBLISHED_COMMITMENTS: Mapping[str, frozenset[str]] = {
    "Oncology": frozenset({"SOS1", "ERBB3", "MAPK1", "STAT3", "AKT1"}),
    "Autoimmune_Inflammation": frozenset({"STAT3", "IL6R", "TYK2", "JAK1", "CD80"}),
    "CNS_Neurodegeneration": frozenset({"CSF1R", "APP", "LRRK2", "BACE1", "TYK2"}),
    "Cardiovascular": frozenset({"TGFBR1", "SOS1", "EPHB4", "PCSK9", "APP"}),
    "MASH_Metabolic": frozenset({"TGFBR1", "CCR2", "GCGR", "CCR5", "MAP3K5"}),
}


def published_commitments(ta_key: str) -> frozenset[str]:
    """What this repository has already shipped for ``ta_key``."""
    return PUBLISHED_COMMITMENTS.get(ta_key, frozenset())


def protected_from_cap() -> frozenset[str]:
    """Targets the discovered cap may not remove, without pulling them into an
    area they were not found in.

    Curating a pathogenic species changes a target's routing, hence its
    degradability score, hence its position in the discovered cut: the first run
    of the species layer dropped NOTCH3 and IL18 out of the atlas entirely --
    silent truncation reappearing in a third place. Correcting a target's
    modality must never be the thing that removes it.

    But the cure has its own trap, and this module has now fallen into it twice:
    adding these symbols to the per-area seed set made ``prefilter_and_prepare``
    *fetch* them for every therapeutic area, so NOTCH3 appeared in all five and
    MAPT turned up in MASH with a negative window. Exemption from the cap and
    eligibility for an area are different things. This set grants only the
    first: a protected target is kept where it was already a candidate, and is
    never fetched into an area where it was not.
    """
    from degradome_atlas import species

    return frozenset(species.PATHOGENIC_SPECIES)


def family_of(symbol: str) -> str | None:
    """The paralogue family ``symbol`` belongs to, or None if it is not in one."""
    return _FAMILY_OF.get(symbol)


#: Proteins whose catalytic function is absent or beside the point, so occupancy
#: cannot remove what they actually do. Listed explicitly because the first
#: version of this module inferred it by searching the Open Targets
#: ``approvedName`` for "pseudokinase" or "scaffold" -- and ERBB3, the canonical
#: pseudokinase scaffold and one of this atlas's own dossier targets, is named
#: "erb-b2 receptor tyrosine kinase 3". It scored zero on the scaffold term and
#: fell out of the pool. A name string is not a biological fact.
PSEUDOKINASES_AND_SCAFFOLDS: frozenset[str] = frozenset({
    "ERBB3", "STK40", "TRIB1", "TRIB2", "TRIB3", "KSR1", "KSR2", "ILK",
    "STRADA", "MLKL", "EPHB6", "PTK7", "ROR1", "ROR2", "RYK", "IRAK2", "IRAK3",
    "CTNNB1", "MYC", "STAT3", "STAT6", "AR", "ESR1", "IKZF1", "IKZF3", "BCL6",
    "GSPT1", "RBM39", "SMARCA2", "BRD4", "MYB", "IRF5", "TARDBP", "HTT",
    "SNCA", "MAPT", "APP", "EML4", "KIF18A", "TRRAP",
})

#: The most degradability a target of each routing class can attain.
#:
#: Open Targets' PROTAC evidence -- ubiquitination sites, measured half-life --
#: comes from proteomics on soluble intracellular proteins, so a membrane or
#: secreted target can never earn those points however good a degradation
#: target it is. Scoring both classes on one scale therefore ranks every
#: extracellular target below every kinase, which is backwards for an atlas
#: whose other half is lysosome-routed degradation: it is how IL6R, ranked #1
#: in autoimmunity, fell out of the candidate pool entirely. Each class is
#: normalised by its own ceiling so the comparison is within modality.
_MAX_UPS = 0.30 + 0.20 + 0.15 + 0.25 + 0.10
_MAX_ETPD = 0.30 + 0.20 + 0.15


def degradability_score(
    *,
    pr_ubiquitination: bool,
    pr_small_molecule_binder: bool,
    pr_half_life: bool,
    pr_literature: bool,
    sm_ligand_or_pocket: bool,
    is_etpd: bool,
    is_scaffold_or_tf: bool,
    symbol: str = "",
) -> float:
    """How tractable is this protein *as a degradation target*, in [0, 1].

    Graded, not binary, and independent of how strongly the gene is linked to a
    disease. The terms are the handles a degrader programme actually needs: a
    way to bind it, evidence the UPS already tags it, evidence somebody has
    reported degrading it, and turnover you can act on. A pure scaffold or
    transcription factor gets a bonus because degradation is the only way to
    remove its function, which is the whole argument for the modality.

    Scored **within routing class**, never across it; see :data:`_MAX_ETPD`.
    """
    scaffold = bool(is_scaffold_or_tf) or symbol in PSEUDOKINASES_AND_SCAFFOLDS

    score = 0.0
    if pr_small_molecule_binder or sm_ligand_or_pocket:
        score += 0.30  # you must be able to bind it
    if pr_literature:
        score += 0.20  # somebody has reported degrading it
    if scaffold:
        score += 0.15  # occupancy cannot remove a scaffold; degradation can
    if not is_etpd:
        # UPS routing only: an E3 has to be able to tag it.
        if pr_ubiquitination:
            score += 0.25
        if pr_half_life:
            score += 0.10

    return round(min(1.0, score / (_MAX_ETPD if is_etpd else _MAX_UPS)), 4)


def is_eligible(
    *,
    disease_association: float,
    genetics_score: float,
    min_association: float = 0.10,
) -> bool:
    """Disease association is a gate, not a ranking signal.

    The old pool put 60% of its weight here and then cut on the total, which
    ranked candidates by how disease-associated they are. A target either has
    enough evidence tying it to the indication to be worth considering, or it
    does not; past that threshold, what distinguishes candidates for a
    *degrader* atlas is degradability.
    """
    return max(float(disease_association), float(genetics_score)) >= min_association


def select_pool(
    candidates: Sequence[Mapping],
    seed_symbols: Iterable[str],
    *,
    discovered_cap: int = DISCOVERED_CAP,
    family_cap: int = FAMILY_CAP,
    protected: Iterable[str] | None = None,
) -> tuple[list[Mapping], dict[str, int]]:
    """Pick the therapeutic area's candidate pool.

    Every curated seed present in ``candidates`` is kept, whatever it scores.
    Discovered candidates are then ranked by ``degradability`` and taken up to
    ``discovered_cap``, with no more than ``family_cap`` from one paralogue
    family. Returns the pool and a report of what was dropped and why, so a
    truncation can never again be invisible.

    ``candidates`` rows need ``symbol`` and ``degradability``.
    """
    seeds = set(seed_symbols)
    # Protected targets are exempt from the cap but were never fetched into this
    # area: they count here only if they are already among the candidates.
    seeds |= {c["symbol"] for c in candidates
              if c["symbol"] in set(protected or ())}
    kept: list[Mapping] = []
    seed_rows = [c for c in candidates if c["symbol"] in seeds]
    discovered = [c for c in candidates if c["symbol"] not in seeds]
    kept.extend(seed_rows)

    discovered.sort(key=lambda c: (-float(c["degradability"]), c["symbol"]))
    family_counts: dict[str, int] = {}
    dropped_by_family = 0
    taken = 0
    for cand in discovered:
        if taken >= discovered_cap:
            break
        fam = family_of(cand["symbol"])
        if fam is not None:
            if family_counts.get(fam, 0) >= family_cap:
                dropped_by_family += 1
                continue
            family_counts[fam] = family_counts.get(fam, 0) + 1
        kept.append(cand)
        taken += 1

    report = {
        "seeds_kept": len(seed_rows),
        "seeds_missing": len(seeds) - len(seed_rows),
        "discovered_available": len(discovered),
        "discovered_kept": taken,
        "discovered_dropped_by_family_cap": dropped_by_family,
        "discovered_dropped_by_cap": max(
            0, len(discovered) - taken - dropped_by_family
        ),
    }
    return kept, report
