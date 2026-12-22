"""Pydantic schema and scientific auditing for BiomeSmith sample recipes."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, Field, model_validator

KingdomType = Literal["bacteria", "archaea", "viruses", "fungi", "host_or_eukaryote"]
NucleicAcidType = Literal["dsDNA", "ssDNA", "ssRNA+", "ssRNA-", "dsRNA"]
AssayType = Literal[
    "shotgun_dna",
    "metatranscriptome_rna",
    "virome_enriched",
    "16s_amplicon",
    "18s_its_amplicon",
    "other",
]
TaxonRole = Literal["baseline", "indicator", "target_pathogen", "host_background", "spike_in"]
GenomePolicy = Literal["reference_or_representative", "specific_accession", "random_genus_species"]
PlatformType = Literal["illumina", "ont_dna", "ont_drs"]
BackendType = Literal["insilicoseq", "badread", "icarust", "pbsim3", "squigulator"]
AmplificationMethod = Literal["none", "pcr", "sispa", "mda", "tiling_amplicon"]


class EvidenceItem(BaseModel):
    source_id: str = Field(..., description="PMID, PMCID, DOI, MGnify study ID, or database name.")
    assay_type: AssayType = "other"
    note: str = Field(default="", description="Verbatim snippet, table reference, or rationale.")


class TaxonEntry(BaseModel):
    name: str
    taxid: int = Field(..., gt=0, description="Canonical NCBI Taxonomy ID.")
    rank: str = "species"
    kingdom: KingdomType
    nucleic_acid: NucleicAcidType = "dsDNA"
    relative_abundance: float = Field(..., gt=0.0, le=1.0)
    abundance_range: tuple[float, float] | None = None
    role: TaxonRole = "baseline"
    genome_policy: GenomePolicy = "reference_or_representative"
    accessions: list[str] = Field(default_factory=list)
    evidence: list[EvidenceItem] = Field(default_factory=list)

    @model_validator(mode="after")
    def validate_policy_and_range(self) -> "TaxonEntry":
        if self.genome_policy == "specific_accession" and not self.accessions:
            raise ValueError(
                f"Taxon '{self.name}' uses genome_policy='specific_accession' but has no accessions."
            )
        if self.abundance_range is not None:
            low, high = self.abundance_range
            if not (0.0 <= low <= high <= 1.0):
                raise ValueError(
                    f"Taxon '{self.name}' has invalid abundance_range {self.abundance_range}."
                )
        return self


class RecipeMetadata(BaseModel):
    name: str
    description: str = ""
    created_by: str = "user"
    draft_mode: Literal["manual", "empirical_mgnify", "hybrid_nlp"] = "manual"


class BiomeSpec(BaseModel):
    label: str
    envo_id: str | None = None
    mgnify_lineage: str | None = None
    sample_matrix: str = "unspecified"
    notes: str = ""


class FragmentationModel(BaseModel):
    model: Literal["lognormal", "uniform", "empirical_drs_5prime_truncation"] = "lognormal"
    mean_bp: int = Field(default=350, gt=20)
    sd_bp: int = Field(default=100, ge=0)
    min_bp: int = Field(default=50, gt=10)


class AmplificationModel(BaseModel):
    method: AmplificationMethod = "none"
    cycles: int = Field(default=0, ge=0, le=50)
    gc_bias_strength: float = Field(default=0.0, ge=0.0, le=1.0)
    chimera_rate: float = Field(default=0.0, ge=0.0, le=0.5)


class LibraryPrepSpec(BaseModel):
    molecule_target: Literal["dna", "rna_cDNA", "total_nucleic_acid"] = "total_nucleic_acid"
    fragmentation: FragmentationModel = Field(default_factory=FragmentationModel)
    rna_degradation_index: float = Field(default=0.0, ge=0.0, le=1.0)
    host_depletion_efficiency: float = Field(default=0.0, ge=0.0, le=0.999)
    amplification: AmplificationModel = Field(default_factory=AmplificationModel)


class SimulationSpec(BaseModel):
    platform: PlatformType = "illumina"
    backend: BackendType = "insilicoseq"
    model_profile: str = "novaseq"
    total_reads: int = Field(default=100_000, gt=0)
    seed: int = 42


class BiomeRecipe(BaseModel):
    schema_version: str = "0.1"
    metadata: RecipeMetadata
    biome: BiomeSpec
    kingdom_fractions: dict[KingdomType, float]
    taxa: list[TaxonEntry] = Field(..., min_length=1)
    library_prep: LibraryPrepSpec = Field(default_factory=LibraryPrepSpec)
    simulation: SimulationSpec = Field(default_factory=SimulationSpec)

    @model_validator(mode="after")
    def validate_abundances(self) -> "BiomeRecipe":
        kf_sum = sum(self.kingdom_fractions.values())
        if abs(kf_sum - 1.0) > 1e-3:
            raise ValueError(f"kingdom_fractions must sum to 1.0 (got {kf_sum:.6f}).")

        taxa_sum = sum(t.relative_abundance for t in self.taxa)
        if abs(taxa_sum - 1.0) > 1e-3:
            raise ValueError(
                f"Sum of taxa relative_abundance must equal 1.0 (got {taxa_sum:.6f})."
            )

        # Verify per-kingdom consistency between declared kingdom_fractions and taxa sums
        by_kingdom: dict[str, float] = {}
        for t in self.taxa:
            by_kingdom[t.kingdom] = by_kingdom.get(t.kingdom, 0.0) + t.relative_abundance

        for kingdom, expected in self.kingdom_fractions.items():
            actual = by_kingdom.get(kingdom, 0.0)
            if abs(actual - expected) > 1e-3:
                raise ValueError(
                    f"Kingdom '{kingdom}' declared fraction {expected:.4f} does not match "
                    f"sum of its taxa ({actual:.4f})."
                )
        return self

    def audit(self) -> list[str]:
        """Return scientific & provenance warnings (non-fatal checks)."""
        warnings: list[str] = []

        missing_evidence = [t.name for t in self.taxa if not t.evidence]
        if missing_evidence:
            warnings.append(
                f"{len(missing_evidence)} taxon/taxa lack literature or database evidence: "
                + ", ".join(missing_evidence[:5])
            )

        assays = {e.assay_type for t in self.taxa for e in t.evidence}
        if assays and assays.issubset({"16s_amplicon", "18s_its_amplicon"}):
            warnings.append(
                "All cited evidence comes from amplicon assays (16S/18S/ITS); viral and "
                "host/eukaryotic fractions may be severely under- or mis-estimated."
            )

        if self.simulation.platform == "ont_drs" and self.library_prep.amplification.method != "none":
            warnings.append(
                "Platform is 'ont_drs' (native RNA, PCR-free) but amplification.method is "
                f"'{self.library_prep.amplification.method}'."
            )

        rna_taxa = [t for t in self.taxa if "RNA" in t.nucleic_acid]
        if self.library_prep.molecule_target == "dna" and rna_taxa:
            warnings.append(
                f"molecule_target='dna' but recipe includes {len(rna_taxa)} RNA viral/transcript "
                "taxa (they will yield 0 reads unless reverse transcription is modelled)."
            )

        return warnings


def load_recipe(path: str | Path) -> BiomeRecipe:
    """Load and validate a BiomeSmith YAML recipe file."""
    raw = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    return BiomeRecipe.model_validate(raw)
