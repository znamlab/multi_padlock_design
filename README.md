# Multi Padlock Design Pipeline

A padlock design workflow for the generation of in situ sequencing padlock probes.
Based originally on code developed in the Mats Nilsson Lab, Stockholm University (Xiaoyan, 2018), expanded to include support for SLURM job parallelisation, the use of Ensembl BLAST databases, non CDS regions, melting temperature based specificity criteria, barcode and hybridisation region design, secondary structure analysis by the lab of Petr Znamenskiy (Becalick, 2025).

## Installation and Setup

First clone the repository and install it with with conda (this will automatically install all required packages):

```bash
git clone git@github.com:znamlab/multi_padlock_design.git
cd multi_padlock_design
conda env create -f environment.yml
```
Then, activate the new environment:

```bash
conda activate multi-padlock-design
```

Next, install the following:
- Install BLAST+ and add it to your `PATH`.
- Install ClustalW2 and add it to your `PATH`.
- Install Clustal-Omega and add it to your `PATH`.


Finally, download the reference databases for BLAST searching. You can do this automatically by running the following command once you've activated your conda environment:
```bash
mpd-download-databases
```
Use `mpd-download-databases --help` to explore options for download.
If a checksum mismatch occurs, this is likely due to an interruption during download from the FTP server.
If you want to select a different version of your refseq/ensembl database or use a different species, you can do so by downloading the data manually from the following locations:
- Download RefSeq mouse/human mRNA sequences from `https://ftp.ncbi.nlm.nih.gov/refseq/`
- You need all files from mRNA_Prot ending with .rna.fna.gz
- Download Ensembl mouse/human CDS and cDNA sequences from `https://ftp.ensembl.org/pub/release-115/fasta/`
- You need the files ending in .all.fa.gz from the cds and cdna subfolders
- If using Ensembl, also download the gencode annotations from `https://ftp.ebi.ac.uk/pub/databases/gencode/`
- You need the gencode.v*.basic.annotation.gtf.gz file from the respective species' latest release
- For Ensembl you also need to download BioMart synonym data from `https://www.ensembl.org/biomart/martview/`. You should download a TSV formatted .txt files with the following fields:
    Gene stable ID
    Gene stable ID version
    Transcript stable ID
    Transcript stable ID version
    HGNC symbol
    Gene Synonym
    Gene description
- Unzip all the .gz files
- Place these files into subfolders called `refseq` and `ensembl`

## Configuration
- Update `multi_padlock_design/config.py` with the paths to the downloaded mRNA sequence files.
- Set the maximum number of parallel threads for multiple sequence alignment (MSA) and BLAST searches in `config.py`.
- Set the probe chemistry with `mode` in `config.py`. The default, `"BARseq"`, designs ligated padlocks (40-nt targets). Set `mode = "STARBARseq"` before designing targets for SNAIL (padlock + primer) probes; this switches the target length, the Tm screen and the off-target model.
- You should also select your reference transcriptome of choice. Ensembl is required if you want to design probes against non CDS regions and blast all probes against these regions for off-target searching.

## Supported Input Files
1. CSV file containing gene acronyms with the corresponding linker and barcode sequences, one gene per row, no header.
2. FASTA file containing target sequences, each with their own FASTA header.

## Usage
If you have access to a SLURM managed HPC cluster, you can create a single job per gene which will run in parallel (recommended for large gene lists):
- Create your CSV or FASTA file as described above. Then run the command:
```
slurm-probe-design <input_file_path>
```
If running locally:
- Create your CSV or FASTA file as described above. Then run the command:
```
probe-design <input_file_path>
```

## Adjustable Parameters
These parameters can be specified at run time if running locally, or can be set for all jobs on SLURM by editing the `multi_padlock_design/config.py` file.
- **Species**: Reference database used for specificity checks and for resolving gene acronyms when FASTA inputs are absent.
- **Padlock arm length**: Length of each target arm (final target sequence length is twice this value).
- **Tm range**: Lower and upper melting temperature bounds, assuming 0.1 µM probe, 0.075 M monovalent salt, 0.01 M bivalent salt, and 20% formamide.

## Specificity Criteria
A target sequence is considered sufficiently specific only if no sequence in the reference database exceeds:
- A melting temperature of 37C for both the left **and** right padlock arm regions (assumed to be necessary for a ligation event to occur). The cutoff is `barseq_tm_cutoff` in `multi_padlock_design/config.py`.
- No gaps or mismatches within 3bp of the ligation site.

## Transcript Blacklist
When using the Ensembl reference transcriptome, variants are normally kept or dropped based on GENCODE Basic annotation. Often, individual variants pass GENCODE checks, but still limit the size of the consensus sequence to something so small not enough probes can be generated. You can additionally exclude specific transcripts on a per-gene basis by setting `blacklist_variant_path` in `multi_padlock_design/config.py` to point to a YAML file. The file should map each gene symbol to a list of versioned Ensembl transcript IDs to exclude, e.g.:
```yaml
Khdrbs2: [ENSMUST00000185666.2]
Pid1: [ENSMUST00000176720.2, ENSMUST00000177458.2]
Pam: []
```
Genes not listed, or listed with an empty list, are unaffected. Leave `blacklist_variant_path` unset (or pointing to a nonexistent file) to disable this filtering entirely.

## Per-probe identifiers
By default all padlocks for a gene share an identical backbone. Optionally, each padlock within a gene can carry a short, error-robust identifier inserted between the barcode and the downstream linker, so individual probes of the same gene can be distinguished in the readout. Enable it in `multi_padlock_design/config.py`:
- `use_padlock_identifiers = True`
- `padlock_identifier_file` (default `multi_padlock_design/barcodes/padlock_identifiers_3bp.txt`)
- `padlock_identifier_min_distance` (Hamming distance of the error-robust tier; default 2)

Identifiers are applied to the final random-subset output (`6.ProbesRandomSubsetN=*`), which gains a `padlock_id` column, so a per-gene probe count must be set. The identifier file is an ordered, tiered list: the leading robust tier is error-detecting (3bp set: 16 codes) and ordered so the fewest bases distinguish the most probes, with a graceful distance-1 extension beyond it. Generate other sets with `python -m multi_padlock_design.barcodes.padlock_identifiers --length 4 --min-distance 3 --out ids.txt`. See [docs/input_format.md](docs/input_format.md) for details.
