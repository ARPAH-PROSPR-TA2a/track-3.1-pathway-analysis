# Aging pathway curation

The three scripts link Columbia's protein, metabolite and DNA methylation assays to Reactome pathways and mark the
linked pathways that belong to 108 curated aging pathways.

## Requirements

Python 3.9 or later, with numpy, SciPy 1.11 or later and openpyxl.

## Run

Run the three scripts in order from the folder that holds `pathway_curation_scripts/`.

```sh
python -I pathway_curation_scripts/download_inputs.py
python -I pathway_curation_scripts/select_aging_pathways.py
python -I pathway_curation_scripts/make_tables.py path/to/analyte_manifests
```

| Step | Script | Reads | Writes |
|---|---|---|---|
| 1 | `download_inputs.py` | the public files under Inputs | `refs/`, `evidence/` |
| 2 | `select_aging_pathways.py` | `refs/`, `evidence/` | `aging_pathways_10_200.csv` (108 pathways) |
| 3 | `make_tables.py` | Columbia's manifests, `refs/`, `evidence/`, the 108 pathways | `tables/` (7 CSV files, one row per assay ID) |

`download_inputs.py` skips files that are already in `refs/` and `evidence/`, and it tries a failed download up to
five times.

## Example

Three assays on three platforms reach the aging pathway Citric acid cycle (TCA cycle), R-HSA-71403, which ranks 19th
of the 108. The protein links through its UniProt ID, the metabolite through the ChEBI ID of fumarate, and the CpG
through FH, the gene whose transcript starts 5 bases away.

| Table | `assay_id` | `molecule_id` | `linked_genes` or `linked_chebi` | `aging_pathways` |
|---|---|---|---|---|
| `olink.csv` | OID42463 | P07954 | FH | R-HSA-9837999, R-HSA-71403 |
| `metabolon.csv` | 1643 | CHEBI:18012 | CHEBI:29806 | R-HSA-71403, R-HSA-611105, R-HSA-70268, R-HSA-9854311, R-HSA-15869 |
| `epicv1.csv` | cg22784167 | chr1:241519804 | FH | R-HSA-9837999, R-HSA-71403 |

## Inputs

`download_inputs.py` saves the public files below. The links give the current versions, which can differ from the
versions behind the delivered tables.

| File | Content | Source |
|---|---|---|
| `refs/UniProt2Reactome.tsv` | UniProt ID → human Reactome pathways | [Reactome](https://reactome.org/download/current/UniProt2Reactome_All_Levels.txt) |
| `refs/NCBI2Reactome.tsv` | Entrez ID → human Reactome pathways | [Reactome](https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt) |
| `refs/ChEBI2Reactome.tsv` | ChEBI ID → human Reactome pathways | [Reactome](https://reactome.org/download/current/ChEBI2Reactome_All_Levels.txt) |
| `refs/ReactomePathways.tsv` | names of the human Reactome pathways | [Reactome](https://reactome.org/download/current/ReactomePathways.txt) |
| `refs/hgnc_complete_set.txt` | gene symbols with Entrez, Ensembl and UniProt IDs | [HGNC](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt) |
| `refs/uniprot_human_names.tsv` | names of human proteins | [UniProt](https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=tsv&fields=accession%2Cid%2Cprotein_name%2Cgene_primary%2Creviewed&query=%28organism_id%3A9606%29) |
| `refs/database_accession.tsv.gz` | ChEBI IDs of HMDB, KEGG, CAS and ChemSpider IDs | [ChEBI](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/database_accession.tsv.gz) |
| `refs/relation.tsv.gz` | tautomers and conjugate acids and bases | [ChEBI](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/relation.tsv.gz) |
| `refs/secondary_ids.tsv.gz` | old ChEBI ID → current ChEBI ID | [ChEBI](https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/secondary_ids.tsv.gz) |
| `refs/unichem_pubchem.txt.gz` | ChEBI ID → PubChem ID | [UniChem](https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id7/src7src22.txt.gz) |
| `refs/unichem_hmdb.txt.gz` | ChEBI ID → HMDB ID | [UniChem](https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id7/src7src18.txt.gz) |
| `refs/refmet.json` | RefMet metabolite names | [Metabolomics Workbench](https://www.metabolomicsworkbench.org/rest/refmet/all_ids) |
| `refs/gencode_v41_tss.tsv` | transcript starts of GENCODE v41 genes (GRCh38) | [GENCODE](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/gencode.v41.annotation.gtf.gz) |
| `refs/epicv1_hg38.tsv` | GRCh38 positions of EPIC v1 probes (B5 manifest) | [Illumina](https://webdata.illumina.com/downloads/productfiles/methylationEPIC/infinium-methylationepic-v-1-0-b5-manifest-file-csv.zip) |
| `refs/models_genes.zip` | aging genes of worm, fly, mouse and yeast | [GenAge](https://genomics.senescence.info/genes/models_genes.zip) |
| `refs/model_to_human.tsv` | best human orthologs of worm, fly, mouse and yeast genes | [Alliance of Genome Resources](https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz) |
| `evidence/*.json` | aging evidence of genes, proteins, CpGs and metabolites | [GitHub](https://github.com/Moqri-Lab/Human-Aging-Atlas/tree/main/data/chunks) |

`make_tables.py` reads Columbia's manifests from the folder named on the command line.

| Platform | File |
|---|---|
| Olink Explore HT | `Proteomics/Olink/Olink Explore HT_Assay list (1).xlsx` |
| SomaScan 11K | `Proteomics/Somascan/SomaScan_11K_Protein_List.csv` |
| Metabolon | `Metabolomics/Metabolon/Ann.csv` |
| IndiPharm | `Metabolomics/IndiPharm/IndiPharm_metabolite_List.csv` |
| EPIC v1 | `DNAm/EPICv1/MethylationEPIC_v-1-0_B4.csv` |
| EPICv2 | `DNAm/EPICv2/EPIC-8v2-0_A2.csv` |
| EPIC-Xtra | `DNAm/EPIC-Xtra/XTRACoRSIV1_SS_20156551_A1 (1).csv` |
