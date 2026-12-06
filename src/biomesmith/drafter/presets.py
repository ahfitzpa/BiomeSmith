"""Preset biome ontology mappings for environmental and host-associated systems."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class BiomePreset:
    key: str
    label: str
    envo_id: str
    mgnify_lineage: str
    default_queries: tuple[str, ...]
    expected_kingdoms: tuple[str, ...]
    matrix_notes: str


BIOME_PRESETS: dict[str, BiomePreset] = {
    "wastewater": BiomePreset(
        key="wastewater",
        label="Municipal wastewater influent",
        envo_id="ENVO:00002001",
        mgnify_lineage="root:Engineered:Wastewater",
        default_queries=(
            '("wastewater" OR "sewage influent") AND ("shotgun metagenom*" OR "metatranscriptom*") AND "relative abundance"',
            '("wastewater" OR "sewage") AND ("virome" OR "viral metagenom*") AND ("crAssphage" OR "PMMoV" OR "norovirus")',
        ),
        expected_kingdoms=("bacteria", "archaea", "viruses", "host_or_eukaryote"),
        matrix_notes="Complex sewage matrix with sewer biofilm, faecal flora, phages, plant viruses and fragmented enteric RNA viruses.",
    ),
    "shellfish": BiomePreset(
        key="shellfish",
        label="Bivalve shellfish digestive tissue",
        envo_id="ENVO:01000254",
        mgnify_lineage="root:Host-associated:Mollusca",
        default_queries=(
            '("oyster" OR "mussel" OR "bivalve" OR "shellfish") AND ("digestive gland" OR "digestive tissue") AND ("metagenom*" OR "microbiome")',
            '("oyster" OR "shellfish") AND ("virome" OR "norovirus" OR "hepatitis A") AND ("sequencing" OR "metatranscriptom*")',
        ),
        expected_kingdoms=("host_or_eukaryote", "bacteria", "archaea", "viruses"),
        matrix_notes="Extreme host background (>85-95% bivalve nucleic acids), polysaccharide PCR inhibitors, marine Vibrio/commensals, trace enteric viruses.",
    ),
    "river": BiomePreset(
        key="river",
        label="Freshwater river water",
        envo_id="ENVO:00000022",
        mgnify_lineage="root:Environmental:Aquatic:Freshwater",
        default_queries=(
            '("river water" OR "freshwater river" OR "lotic") AND ("shotgun metagenom*" OR "microbiome") AND "relative abundance"',
            '("river" OR "freshwater") AND ("virome" OR "viral metagenom*") AND "bacteriophage"',
        ),
        expected_kingdoms=("bacteria", "archaea", "viruses", "host_or_eukaryote"),
        matrix_notes="Planktonic freshwater bacteria (Polynucleobacter, Limnohabitans, Actinobacteria), cyanophages, anthropogenic runoff signal.",
    ),
    "lake": BiomePreset(
        key="lake",
        label="Freshwater lake epilimnion",
        envo_id="ENVO:00000020",
        mgnify_lineage="root:Environmental:Aquatic:Freshwater:Lentic",
        default_queries=(
            '("freshwater lake" OR "lacustrine") AND ("shotgun metagenom*" OR "metatranscriptom*") AND "relative abundance"',
            '("freshwater lake") AND ("virome" OR "cyanophage" OR "phytoplankton")',
        ),
        expected_kingdoms=("bacteria", "archaea", "viruses", "host_or_eukaryote"),
        matrix_notes="Stratified freshwater community with cyanobacteria, Actinobacteria (acI), microeukaryotic algae, and cyanophages.",
    ),
    "seawater": BiomePreset(
        key="seawater",
        label="Coastal marine seawater",
        envo_id="ENVO:00002149",
        mgnify_lineage="root:Environmental:Aquatic:Marine",
        default_queries=(
            '("seawater" OR "coastal marine") AND ("shotgun metagenom*" OR "Tara Oceans") AND "relative abundance"',
            '("marine virome" OR "seawater virome") AND ("pelagiphage" OR "cyanophage" OR "RNA virus")',
        ),
        expected_kingdoms=("bacteria", "archaea", "viruses", "host_or_eukaryote"),
        matrix_notes="SAR11/Pelagibacter, Prochlorococcus/Synechococcus, Thaumarchaeota, high abundance of marine phages and protists.",
    ),
    "soil": BiomePreset(
        key="soil",
        label="Temperate agricultural / bulk soil",
        envo_id="ENVO:00001998",
        mgnify_lineage="root:Environmental:Terrestrial:Soil",
        default_queries=(
            '("bulk soil" OR "agricultural soil") AND "shotgun metagenom*" AND "relative abundance"',
            '("soil virome" OR "soil viral metagenom*") AND ("phage" OR "fungi")',
        ),
        expected_kingdoms=("bacteria", "archaea", "viruses", "host_or_eukaryote"),
        matrix_notes="Extreme alpha diversity, humic acid PCR inhibitors, Actinobacteria/Acidobacteria/Proteobacteria, fungi, and soil phages.",
    ),
    "human_gut": BiomePreset(
        key="human_gut",
        label="Human gut (faecal metagenome)",
        envo_id="ENVO:00002003",
        mgnify_lineage="root:Host-associated:Human:Digestive system:Large intestine:Fecal",
        default_queries=(
            '("human gut" OR "fecal metagenome" OR "faecal metagenome") AND "shotgun metagenom*" AND "relative abundance"',
            '("human gut virome") AND ("crAssphage" OR "Caudoviricetes")',
        ),
        expected_kingdoms=("bacteria", "archaea", "viruses", "host_or_eukaryote"),
        matrix_notes="Bacteroidota/Bacillota dominated, Methanobrevibacter, gut bacteriophages and low (<5%) human host DNA.",
    ),
    "fermented_food": BiomePreset(
        key="fermented_food",
        label="Fermented food and beverage matrix",
        envo_id="ENVO:00002002",
        mgnify_lineage="root:Engineered:Food production",
        default_queries=(
            '("fermented food" OR "kimchi" OR "kefir" OR "cheese" OR "sourdough") AND "shotgun metagenom*" AND "relative abundance"',
            '("fermented food" OR "dairy" OR "fermentation") AND ("bacteriophage" OR "yeast" OR "fungi") AND "metagenom*"',
        ),
        expected_kingdoms=("bacteria", "fungi", "viruses", "host_or_eukaryote"),
        matrix_notes="Lactic acid bacteria (Lactobacillus, Leuconostoc, Lactococcus), yeasts and fungi (Saccharomyces, Kluyveromyces), dairy or plant phages and substrate DNA.",
    ),
}
