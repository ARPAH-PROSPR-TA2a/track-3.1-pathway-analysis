"""Download the public files that select_aging_pathways.py and make_tables.py read, into refs/ and evidence/.

Run first:  python -I download_inputs.py   (Python 3, no other packages)
A file already in refs/ or evidence/ is kept, so a rerun uses the same version. Delete a file to download its
current version. Each download adds a line to SOURCES.tsv in its folder: file name, URL, date and SHA-256 checksum.
"""
import gzip
import hashlib
import http.client
import io
import json
import re
import time
import urllib.request
import zipfile
from datetime import date
from pathlib import Path

FOLDER = Path(__file__).resolve().parents[1]  # one level up: the folder that holds refs/ and evidence/
REFS = FOLDER / "refs"                  # public reference files
EVIDENCE_FILES = FOLDER / "evidence"    # aging evidence of genes, proteins, CpGs and metabolites
TRIES = 5                               # a server can drop a download (ftp.ebi.ac.uk), so a file gets 5 tries
WAIT = 30                               # seconds between two tries


def download(url, keep):
    """The bytes of the file at url, or of the lines that keep returns."""
    request = urllib.request.Request(url, headers={"User-Agent": "FAST-Q3"})  # Reactome refuses Python's default
    with urllib.request.urlopen(request, timeout=600) as web:  # stop after 600 s without data
        if keep is None:
            return web.read()  # the whole file, unchanged (a .gz file stays zipped)
        # line by line, so a large file never sits in memory whole (a .zip file has to be read whole first)
        if url.endswith(".zip"):
            archive = zipfile.ZipFile(io.BytesIO(web.read()))  # Illumina's EPIC v1 manifest, one CSV file
            lines = io.TextIOWrapper(archive.open(archive.namelist()[0]), encoding="utf-8")
        elif url.endswith(".gz"):
            lines = gzip.open(web, "rt", encoding="utf-8")  # unzip while reading
        else:
            lines = (line.decode("utf-8") for line in web)  # bytes -> text
        kept = []
        for line in lines:
            text = keep(line)  # a human Reactome row, or None to drop the line
            if text:
                kept.append(text)
        return "".join(kept).encode("utf-8")  # bytes, for saving and the checksum


def fetch(path, url, keep=None):
    """Download url to path, unless path exists, and log it in SOURCES.tsv.
    keep: None saves the whole download. A function saves only the lines it returns, for example
    human_reactome keeps the human rows of a Reactome file."""
    if path.exists():
        return
    print(f"downloading {path.name}")  # path.name: UniProt2Reactome.tsv
    for attempt in range(1, TRIES + 1):
        try:
            data = download(url, keep)
            break
        except (OSError, http.client.HTTPException, EOFError) as error:  # a dropped or cut-off download
            if attempt == TRIES:
                raise
            print(f"  try {attempt} of {TRIES} failed ({error}), next try in {WAIT} s")
            time.sleep(WAIT)
    path.parent.mkdir(exist_ok=True)  # create refs/ or evidence/ if missing
    path.write_bytes(data)
    # one line in SOURCES.tsv: file name, URL, date and SHA-256 checksum
    with open(path.parent / "SOURCES.tsv", "a", encoding="utf-8") as log:
        log.write(f"{path.name}\t{url}\t{date.today()}\t{hashlib.sha256(data).hexdigest()}\n")


def human_reactome(line):
    """Reactome line -> "ID<tab>pathway" for human rows, None for other species."""
    f = line.rstrip("\n").split("\t")
    return f"{f[0]}\t{f[1]}\n" if len(f) > 5 and f[5] == "Homo sapiens" else None


def human_pathway_name(line):
    """Reactome pathway line -> "pathway<tab>name" for human pathways, None for other species."""
    f = line.rstrip("\n").split("\t")
    return f"{f[0]}\t{f[1]}\n" if len(f) > 2 and f[2] == "Homo sapiens" else None


def transcript_start(line):
    """GENCODE line -> chromosome, start, strand, gene ID, name and type of a transcript, None otherwise."""
    f = line.split("\t")
    if len(f) < 9 or f[2] != "transcript":
        return None
    attributes = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))
    start = f[3] if f[6] == "+" else f[4]  # on the - strand, a transcript starts at its end
    return "\t".join([f[0], start, f[6], attributes["gene_id"], attributes["gene_name"],
                      attributes["gene_type"]]) + "\n"


def epic_v1_hg38(line):
    """Illumina EPIC v1 B5 line -> "probe<tab>chromosome<tab>position" in GRCh38 (cg07881041 -> chr19, 5236005)."""
    f = line.rstrip("\n").split(",")
    if len(f) != 52 or f[48] in ("", "NA", "CHR_hg38"):  # a heading or control line, or a probe with no position
        return None
    return f"{f[0]}\t{f[48]}\t{int(f[49]) + 1}\n"  # Start_hg38 counts from 0, MAPINFO from 1


MODEL_TAXA = {"NCBITaxon:6239", "NCBITaxon:7227", "NCBITaxon:10090", "NCBITaxon:559292"}  # worm, fly, mouse, yeast


def best_human_ortholog(line):
    """Alliance line -> "taxon<tab>model gene<tab>human gene" for a best human ortholog (worm daf-2 -> IGF1R)."""
    f = line.rstrip("\n").split("\t")
    best = len(f) > 12 and f[2] in MODEL_TAXA and f[6] == "NCBITaxon:9606" and f[11] == "Yes"  # f[11]: IsBestScore
    return f"{f[2]}\t{f[1]}\t{f[5]}\n" if best else None


REACTOME = "https://reactome.org/download/current/"
CHEBI = "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
UNICHEM = "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id7/"
# name in refs/ -> (URL, keep function)
DOWNLOADS = {
    # Reactome pathways and the genes, proteins and metabolites in them
    "UniProt2Reactome.tsv": (REACTOME + "UniProt2Reactome_All_Levels.txt", human_reactome),
    "NCBI2Reactome.tsv": (REACTOME + "NCBI2Reactome_All_Levels.txt", human_reactome),
    "ChEBI2Reactome.tsv": (REACTOME + "ChEBI2Reactome_All_Levels.txt", human_reactome),
    "ReactomePathways.tsv": (REACTOME + "ReactomePathways.txt", human_pathway_name),
    # gene, protein and metabolite names and IDs
    "hgnc_complete_set.txt": ("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/"
                              "hgnc_complete_set.txt", None),
    "uniprot_human_names.tsv": ("https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=tsv"
                                "&fields=accession%2Cid%2Cprotein_name%2Cgene_primary%2Creviewed"
                                "&query=%28organism_id%3A9606%29", None),
    "database_accession.tsv.gz": (CHEBI + "database_accession.tsv.gz", None),
    "relation.tsv.gz": (CHEBI + "relation.tsv.gz", None),
    "secondary_ids.tsv.gz": (CHEBI + "secondary_ids.tsv.gz", None),
    "unichem_pubchem.txt.gz": (UNICHEM + "src7src22.txt.gz", None),
    "unichem_hmdb.txt.gz": (UNICHEM + "src7src18.txt.gz", None),
    "refmet.json": ("https://www.metabolomicsworkbench.org/rest/refmet/all_ids", None),
    # transcript starts, for the gene of a CpG
    "gencode_v41_tss.tsv": ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/"
                            "gencode.v41.annotation.gtf.gz", transcript_start),
    # GRCh38 positions of the EPIC v1 probes, because the B4 manifest gives GRCh37
    "epicv1_hg38.tsv": ("https://webdata.illumina.com/downloads/productfiles/methylationEPIC/"
                        "infinium-methylationepic-v-1-0-b5-manifest-file-csv.zip", epic_v1_hg38),
    # GenAge aging genes of model organisms, and their human orthologs
    "models_genes.zip": ("https://genomics.senescence.info/genes/models_genes.zip", None),
    "model_to_human.tsv": ("https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz",
                           best_human_ortholog),
}
for file, (url, keep) in DOWNLOADS.items():
    fetch(REFS / file, url, keep)

# Aging evidence, whose manifest lists the record files (gene-000.json)
EVIDENCE_URL = "https://raw.githubusercontent.com/Moqri-Lab/Human-Aging-Atlas/main/data/"
fetch(EVIDENCE_FILES / "manifest.json", EVIDENCE_URL + "manifest.json")
entities = json.loads((EVIDENCE_FILES / "manifest.json").read_text(encoding="utf-8"))["entities"]
for entity in ("gene", "protein", "cpg", "metabolite"):
    for chunk in entities[entity]["chunks"]:
        fetch(EVIDENCE_FILES / chunk, EVIDENCE_URL + "chunks/" + chunk)
print("refs/ and evidence/ are complete")
