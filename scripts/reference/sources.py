"""Public annotations behind the reference tables: where they live and how to read them.

Everything is downloaded once into a cache directory. Coordinates returned
here are 0-based; intervals are half-open.
"""

from __future__ import annotations

import gzip
import hashlib
import random
import re
import shutil
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

UCSC_ASSEMBLIES = ("hg38", "mm10", "rn6", "canFam3", "rheMac8", "galGal5", "danRer7", "danRer11", "dm6", "ce6",
                   "ce11", "sacCer3")
NCBI = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/"
GENOMES = {
    **{a: f"https://hgdownload.soe.ucsc.edu/goldenPath/{a}/bigZips/{a}.fa.gz" for a in UCSC_ASSEMBLIES},
    "TAIR10": NCBI + "001/735/GCF_000001735.4_TAIR10.1/GCF_000001735.4_TAIR10.1_genomic.fna.gz",
    "Amel_4.5": NCBI + "002/195/GCF_000002195.4_Amel_4.5/GCF_000002195.4_Amel_4.5_genomic.fna.gz",
    "ASM294v2": NCBI + "002/945/GCF_000002945.1_ASM294v2/GCF_000002945.1_ASM294v2_genomic.fna.gz",
    "B73_RefGen_v3": NCBI + "005/005/GCF_000005005.1_B73_RefGen_v3/GCF_000005005.1_B73_RefGen_v3_genomic.fna.gz",
    "ASM276v2": NCBI + "002/765/GCF_000002765.4_ASM276v2/GCF_000002765.4_ASM276v2_genomic.fna.gz",
}
CLADES = {
    "human": "mammal", "macaque": "mammal", "mouse": "mammal", "rat": "mammal", "dog": "mammal", "chicken": "bird",
    "zebrafish": "fish", "fly": "insect", "honeybee": "insect", "worm": "nematode", "arabidopsis": "plant",
    "maize": "plant", "budding_yeast": "fungus", "fission_yeast": "fungus", "plasmodium": "apicomplexan",
}
# EPDnew (Eukaryotic Promoter Database, CC BY 4.0): species -> (module, file code, assembly)
EPD = {
    "human": ("H_sapiens", "Hs", "hg38"), "macaque": ("M_mulatta", "Rm", "rheMac8"),
    "mouse": ("M_musculus", "Mm", "mm10"), "rat": ("R_norvegicus", "Rn", "rn6"),
    "dog": ("C_familiaris", "Cf", "canFam3"), "chicken": ("G_gallus", "Gg", "galGal5"),
    "zebrafish": ("D_rerio", "Dr", "danRer7"), "fly": ("D_melanogaster", "Dm", "dm6"),
    "honeybee": ("A_mellifera", "Am", "Amel_4.5"), "worm": ("C_elegans", "Ce", "ce6"),
    "arabidopsis": ("A_thaliana", "At", "TAIR10"), "maize": ("Z_mays", "Zm", "B73_RefGen_v3"),
    "budding_yeast": ("S_cerevisiae", "Sc", "sacCer3"), "fission_yeast": ("S_pombe", "Sp", "ASM294v2"),
    "plasmodium": ("P_falciparum", "Pf", "ASM276v2"),
}
# Chromatin annotations: species -> assembly. ChIP-Atlas (CC BY 4.0) unless noted.
CHROMATIN = {"human": "hg38", "mouse": "mm10", "rat": "rn6", "fly": "dm6", "worm": "ce11",
             "budding_yeast": "sacCer3", "zebrafish": "danRer11", "arabidopsis": "TAIR10"}
CHIP_ATLAS = "https://chip-atlas.dbcls.jp/data/"
# (ATAC-seq, H3K27ac) minimum peaks per experiment; smaller genomes yield fewer peaks
MIN_PEAKS = {"hg38": (20000, 10000), "mm10": (20000, 10000), "rn6": (20000, 10000), "dm6": (5000, 3000),
             "ce11": (2000, 1500), "sacCer3": (800, 0)}
DANIO_STAGES = ("dome", "Epi75", "Hpf12", "prim5", "longPec")  # DANIO-CODE (CC BY 4.0)
DANIO = "https://danio-code.irb.hr/files/annotations/danRer11/{}_PADREs.bed.gz"
PLANT_DEEPSEA = "https://xielab.hzau.edu.cn/PlantDeepSEA/model_and_data/training_data/ar.zip"
ARABIDOPSIS = {"chr01": "NC_003070.9", "chr02": "NC_003071.7", "chr03": "NC_003074.8", "chr04": "NC_003075.7",
               "chr05": "NC_003076.8"}
REFGENE = "https://hgdownload.soe.ucsc.edu/goldenPath/{}/database/refGene.txt.gz"
REFGENE_ASSEMBLIES = ("hg38", "mm10", "rn6", "dm6", "ce11", "danRer11")
CCRE = {"hg38": "https://downloads.wenglab.org/Registry-V3/GRCh38-cCREs.bed",  # ENCODE registry of cCREs
        "mm10": "https://downloads.wenglab.org/Registry-V3/mm10-cCREs.bed"}

_FOREIGN = re.compile(r"spike", re.IGNORECASE)
_OTHER_MARK = re.compile(r"H3K27me|H3K9me|H3K4me|H3K36me|H3K9ac|H4K")
downloads: dict[str, dict[str, object]] = {}  # url -> size and checksum, for the manifest


class Missing(Exception):
    """The remote file does not exist."""


def fetch(url: str, path: Path, attempts: int = 5) -> Path:
    """Download ``url`` to ``path`` unless it is already there."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_name(path.name + ".part")
        for attempt in range(attempts):
            try:
                request = urllib.request.Request(url, headers={"User-Agent": "bridge-lm reference build"})
                with urllib.request.urlopen(request, timeout=300) as response, open(part, "wb") as out:
                    shutil.copyfileobj(response, out, 1 << 20)
                part.replace(path)
                break
            except urllib.error.HTTPError as exc:
                if exc.code in (403, 404):
                    raise Missing(url) from exc
                if attempt == attempts - 1:
                    raise
            except (urllib.error.URLError, TimeoutError, ConnectionError):
                if attempt == attempts - 1:
                    raise
            time.sleep(5 * (attempt + 1))
    if path.stat().st_size < (1 << 28):
        downloads[url] = {"bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    else:
        downloads[url] = {"bytes": path.stat().st_size}
    return path


def lines(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        yield from handle


def genome_fasta(assembly: str, cache: Path) -> Path:
    path = cache / "genomes" / f"{assembly}.fa"
    if not path.exists():
        packed = fetch(GENOMES[assembly], path.with_name(path.name + ".gz"))
        with gzip.open(packed, "rb") as source, open(path.with_name(path.name + ".part"), "wb") as out:
            shutil.copyfileobj(source, out, 1 << 22)
        path.with_name(path.name + ".part").replace(path)
        packed.unlink()
    downloads[GENOMES[assembly]] = {"bytes_uncompressed": path.stat().st_size}
    return path


def epd_tss(species: str, cache: Path) -> list[tuple[str, int, str]]:
    """Experimentally supported transcription start sites as ``(chromosome, position, strand)``."""
    module, code, assembly = EPD[species]
    ucsc = assembly in UCSC_ASSEMBLIES  # BED uses UCSC names, SGA uses the RefSeq accessions of the NCBI FASTA
    name = f"{code}_EPDnew.{'bed' if ucsc else 'sga'}"
    path = fetch(f"https://epd.expasy.org/ftp/epdnew/{module}/current/{name}", cache / "epd" / name)
    sites = []
    for line in lines(path):
        f = line.split()
        if ucsc and len(f) >= 8 and f[5] in "+-":
            sites.append((f[0], int(f[6]) if f[5] == "+" else int(f[7]) - 1, f[5]))
        elif not ucsc and len(f) >= 4 and f[1] == "TSS":
            sites.append((f[0], int(f[2]) - 1, f[3]))
    return sites


def refgene_tss(assembly: str, cache: Path) -> list[tuple[str, int]]:
    """Start sites of every RefSeq transcript (used only to keep promoters out of distal sets)."""
    path = fetch(REFGENE.format(assembly), cache / "refgene" / f"{assembly}.txt.gz")
    sites = set()
    for line in lines(path):
        f = line.split("\t")
        sites.add((f[2], int(f[4]) if f[3] == "+" else int(f[5]) - 1))
    return sorted(sites)


def ccre(assembly: str, cache: Path) -> list[tuple[str, int, int]]:
    path = fetch(CCRE[assembly], cache / "ccre" / f"{assembly}.bed")
    return [(f[0], int(f[1]), int(f[2])) for f in (line.split("\t") for line in lines(path)) if len(f) >= 3]


def _interleave(queues: list[list]) -> list:
    out, queues = [], [list(q) for q in queues]
    while any(queues):
        out += [q.pop(0) for q in queues if q]
    return out


def chip_atlas_candidates(cache: Path, wanted: set[tuple[str, str]], seed: int = 0) -> dict[tuple[str, str], list[str]]:
    """Experiments per ``(assembly, antigen)`` in the order they are tried.

    Experiments must have at least 60% mapped reads and the minimum peak count
    of their genome. The order cycles through cell-type classes and, within a
    class, through cell types, so that no tissue dominates a panel.
    """
    path = fetch(CHIP_ATLAS + "metadata/experimentList.tab", cache / "chip-atlas" / "experimentList.tab")
    rows: dict[tuple[str, str], dict[str, dict[str, list[str]]]] = {key: {} for key in wanted}
    for line in lines(path):
        f = line.rstrip("\n").split("\t")
        key = (f[1], f[3]) if len(f) > 7 else None
        if key not in rows:
            continue
        try:
            _, mapped, _, peaks = (float(x) for x in f[7].split(","))
        except ValueError:
            continue
        described = " ".join(f[8:])
        if _FOREIGN.search(described) or (f[3] == "H3K27ac" and _OTHER_MARK.search(described)):
            continue  # spike-in chromatin of another species, or a library described as another mark
        if mapped >= 60 and peaks >= MIN_PEAKS[f[1]][0 if f[3] == "ATAC-Seq" else 1]:
            rows[key].setdefault(f[4], {}).setdefault(f[5], []).append(f[0])
    order = {}
    for key, classes in rows.items():
        rng = random.Random(f"{seed}:{key}")
        queues = []
        for cell_class in sorted(classes):
            types = [sorted(ids) for _, ids in sorted(classes[cell_class].items())]
            for ids in types:
                rng.shuffle(ids)
            queues.append(_interleave(types))
        order[key] = _interleave(queues)
    return order


def chip_atlas_peaks(assembly: str, experiment: str, cache: Path) -> list[tuple[str, int, int, int]]:
    """MACS2 peaks (q < 1e-5) of one experiment as ``(chromosome, start, end, summit)``."""
    path = fetch(f"{CHIP_ATLAS}{assembly}/eachData/bed05/{experiment}.05.bed",
                 cache / "chip-atlas" / assembly / f"{experiment}.05.bed")
    peaks = []
    for line in lines(path):
        f = line.split("\t")
        if len(f) >= 3 and f[1].isdigit():
            start, end = int(f[1]), int(f[2])
            offset = int(f[9]) if len(f) >= 10 and f[9].strip().lstrip("-").isdigit() else -1
            peaks.append((f[0], start, end, start + offset if 0 <= offset < end - start else (start + end) // 2))
    return peaks


def danio_code(cache: Path) -> dict[str, list[tuple[str, int, int, str]]]:
    """Reproducible ATAC-seq regions per developmental stage with their chromatin state."""
    stages = {}
    for stage in DANIO_STAGES:
        path = fetch(DANIO.format(stage), cache / "danio-code" / f"{stage}_PADREs.bed.gz")
        stages[stage] = [(f[0], int(f[1]), int(f[2]), f[3]) for f in (line.split("\t") for line in lines(path))
                         if len(f) >= 4 and f[1].isdigit()]
    return stages


def plant_deepsea_arabidopsis(cache: Path) -> dict[str, list[tuple[str, int, int]]]:
    """ATAC-seq and DNase-seq peaks of 19 Arabidopsis samples (PlantDeepSEA training data)."""
    path = fetch(PLANT_DEEPSEA, cache / "plantdeepsea" / "ar.zip")
    samples: dict[str, list[tuple[str, int, int]]] = {}
    with zipfile.ZipFile(path) as archive:
        with archive.open("ar/sorted_Dnase_rm_low_and_ATAC_all_peak_sorted.bed") as handle:
            for raw in handle:
                f = raw.decode().split()
                if len(f) >= 4 and f[0] in ARABIDOPSIS:
                    samples.setdefault(f[3], []).append((ARABIDOPSIS[f[0]], int(f[1]), int(f[2])))
    return samples
