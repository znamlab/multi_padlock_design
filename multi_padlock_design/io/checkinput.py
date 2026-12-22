# for multi_padlock_design
# Xiaoyan, 2018

import os
from pathlib import Path

import pandas as pd

import multi_padlock_design.config as config
from multi_padlock_design.io import (
    createoutput,
    formatrefseq,
    readfastafile,
    retrieveseq,
)
from multi_padlock_design.io.gene_utils import get_gene_synonyms

Acronyms = []
Seq = []
Headers = []


def correctinput(string):
    """Change from backslash to slash"""
    string = string.encode("unicode-escape").decode()  # un-escape escape characters
    string = string.replace("\\", "/")  # change every unescaped backslash to slash
    string = string.replace(
        "//", "/"
    )  # change original double backslash (one for escaping) to one slash
    return string


def checkspecies(species):
    """Only human and mouse are currently supported"""
    success = False
    if species not in ["mouse", "human"]:
        print("Could not identify species. Try again.")
    else:
        success = True
    return success


def readgenefile(genefile):
    """Get the gene list"""
    success = False
    try:
        with open(str(genefile), "r") as f:
            lines = [line.rstrip("\n").split(",") for line in f]
            genes = [line[0] for line in lines]
            linkers = [line[1:] for line in lines]
            success = True
    except IOError:
        print("Gene list file not found. Try again.")
        genes = []
        linkers = []
    return success, genes, linkers


def readseqfile():
    """Import sequences when gene list is not available"""
    success_f = False
    while not success_f:  # get input sequences if it is given instead of gene acronyms
        seqfile = input("File containing target sequences in FASTA format: ")
        seqfile = correctinput(seqfile)
        success_f, headers, sequences = readfastafile.readfasta(seqfile)
        headers_wpos = []
        basepos = []
        for c, header in enumerate(headers):
            headers_wpos.append(header + ", 1 to " + str(len(sequences[c])))
            basepos.append([0, len(sequences[c])])

    return success_f, seqfile, headers, sequences, headers_wpos, basepos


def makeoutputdir(outdir):
    """Create output directory"""
    success = False
    try:
        # os.mkdir(outdir) Causes Disk Quota Error 122
        Path(outdir).mkdir(exist_ok=True)
        success = True
    except FileExistsError as e:
        if "Errno 17" in str(e):
            print("Directory already existing.")
            success = True
    except OSError as e:
        # WindowsError is not available on all Python builds / platforms.
        # OSError covers platform-specific OS errors including WindowsError.
        if "Error 183" in str(e):  # already existing (Windows)
            print("Directory already existing.")
            success = True
        elif "Error 3" in str(e):  # directory does not exist (Windows)
            try:
                Path(outdir).mkdir(parents=True, exist_ok=True)
                # os.makedirs(outdir)  # create subdirectories
                success = True
            except Exception:
                print("Could not create output directory. Try again.")
    return success


def armlength(armlen):
    """Length of a padlock probe arm"""
    success = False
    if not armlen > 6:
        print("Padlock arm length too short. Should be at least 7. Try again")
    else:
        success = True
    return success


def totallength(totallen):
    """Total length of the target sequence"""
    success = False
    if not totallen > 40:
        print("Total length too short. Should be at least 40. Try again")
    else:
        success = True
    return success


def spacing(interval):
    """Minimum distance between two targets"""
    success = False
    if not interval >= 0:
        print("Spacing must be at least 0. Try again.")
    else:
        success = True
    return success


def tmthreshold(t1, extreme):
    """Lower threshold for Tm screening"""
    success = False
    if t1 < extreme:
        print("Threshold must be higher than " + str(extreme) + ". Try again.")
    else:
        success = True
    return success


def nprobes(n):
    """Fixed number of probes per gene"""
    success = False
    if not n >= 1:
        print("Fixed number of probes per gene must be at least 1. Try again.")
    else:
        success = True
    return success


def getdesigninput():
    """Get keyboard inputs for probe design

    Returns:
        tuple: (
            design_input (str, int, int, int, int, str):
                species, arm length, interval, Tm thresholds, number of probes per gene,
            output parameters (str, str):
                output directory, temporary output directory,
            gene parameters (list, list, list, list):
                gene acronyms, linkers, headers, variants,
            design input (list, list, list, list):
                base positions, headers with positions, sequences,
                variants matching sequences
        )

    """
    success_s = False  # species
    success_g = False  # gene acronyms
    success_f = False  # fasta file
    success_d = False  # output directory
    success_a = False  # arm length
    success_l = False  # total length
    success_i = False  # interval between targets
    success_t = False  # Tm threshold
    success_n = False  # fixed number of output sequences
    success_type = False  # input type"

    while not success_d:
        outdir = input("Output directory: ")
        outdir = correctinput(outdir)
        if outdir.find(" ") > -1:
            print("No whitespace allowed in the directory path!")
        else:
            success_d = makeoutputdir(outdir)

    # create temporary output folder
    outdir_temp = createoutput.tempdir(outdir)
    t = outdir_temp.split("TempFolder")[1]
    os.makedirs(outdir_temp, exist_ok=True)

    # loop until all the keyboard inputs are correct
    while not success_s:
        species = input("Specify the species (human or mouse): ").lower()
        success_s = checkspecies(species)

    # if species in (["human", "mouse"]):
    # when human or mouse, possible to load only gene list

    while not success_type:
        input_type = input(
            "Is your input file a .csv gene list "
            "or a fasta file containing one or more sequences? "
            "(type 'csv' or 'fasta'): "
        ).lower()
        if input_type in ["csv", "fasta"]:
            success_type = True
        else:
            print("Please type 'csv' or 'fasta'")

    while not success_g:
        genefile = input(
            "If providing a .csv file containing gene acronyms "
            "(text/csv file with one gene per row, or with linker sequences) \n"
            "Enter the file path: \n"
            "Else, press Enter if you have fasta input sequences.\n"
        )
        if len(genefile):
            print(f"Reading gene list from {genefile}")
            genefile = correctinput(genefile)
            success_g, allgenes, alllinkers = readgenefile(genefile)
            # remove gene name duplicates
            genes = []
            linkers = []
            for c, name in enumerate(allgenes):
                if name not in genes:
                    genes.append(name)
                    linkers.append(alllinkers[c])
            unique_genes_count = len(genes)
            print(f"Found {unique_genes_count} unique gene(s)")
            # genes = list(set(genes))
        else:
            success_g = True
            (
                success_f,
                seqfile,
                headers,
                sequences,
                headers_wpos,
                basepos,
            ) = readseqfile()
            toavoid = [":", "/", "\\", "[", "]", "?", '"', " ", "<", ">"]
            genes = []
            linkers = []
            variants = []
            print(f"Read {len(headers)} sequences from {seqfile}")
            print(f"Headers: {headers}")
            for header in headers:
                for i in toavoid:
                    header = header.replace(i, "")
                header = header.replace(",", "-")
                genes.append(header)
            # Convert to Ensembl gene names
            # Load the conversion table
            conversion_table = pd.read_csv(
                "/nemo/lab/znamenskiyp/home/users/becalia/code/multi_padlock_design/data/olfr_consensus_cds_3utr_annotations.csv"
            )

            # Build symbol(lowercased) -> first-seen alias mapping
            # (preserves original behavior)
            symbol_to_alias = {}
            for _, row in conversion_table.iterrows():
                symbol = str(row["gene_name"])
                aliases = [
                    a.strip() for a in str(row["gene_symbol"]).split(",") if a.strip()
                ]
                key = symbol.lower()
                if aliases and key not in symbol_to_alias:
                    symbol_to_alias[key] = aliases[0]

            def to_alias(name: str) -> str:
                """Return the alias for a given gene name,
                or the original if none found."""
                return symbol_to_alias.get(name.lower(), name)

            genes = [to_alias(g) for g in genes]
            print(f"Genes: {genes}")

            # --- Retrieve sequences / hits ---
            hits = retrieveseq.querygenes(genes, species)
            print(f"Hits: {hits}")

            retrieveseq.loaddb(species)
            Headers = retrieveseq.Headers

            # --- Collect variants and multi-hit headers for MSA ---
            variants = []
            headersMSA = []

            def variant_id_from_header(h: str) -> str:
                # Strip leading '>' (if present) and the suffix after the first dot
                return h[1:].split(".", 1)[0]

            # own variants of each input sequence, so that one sequence's
            # variants never excuse a hit of another
            variants_matching_sequence = [
                [variant_id_from_header(Headers[i]) for i in hit] for hit in hits[0]
            ]
            for hit in hits[0]:
                if len(hit) == 1:
                    # FIX: append the whole variant id (not characters of the string)
                    variants.append(variant_id_from_header(Headers[hit[0]]))
                elif len(hit) > 1:
                    print("Checking hits")
                    tempheaders = [Headers[i] for i in hit]
                    headersMSA.append(tempheaders)
                    variants.extend(variant_id_from_header(h) for h in tempheaders)
                # if len(hit) == 0: nothing to do

            # One entry per input header, as in original
            linkers = [[] for _ in headers]

            print(f"Variants: {variants}")
    # else:
    #     success_f, seqfile, headers, headers_wpos, sequences = readseqfile()
    #     basepos = []
    #     linkers = []

    while not success_a:
        armlen = input("Length of one padlock arm (nt): ")
        print(f"Received arm length input: {armlen}")
        success_a = armlength(int(armlen))

    while not success_l:
        totallen = input("Total length of the target sequence (nt): ")
        if totallen is None:
            totallen = 2 * armlen
        success_l = armlength(int(totallen))

    while not success_i:
        interval = input("The minimum number of nucleotides between targets: ")
        success_i = spacing(int(interval))
        print(f"Received interval input: {interval}")

    while not success_t:
        t1 = input(
            "The lower threshold for target Tm\n"
            "(0.1 uM oligo conc., 0.075 M monovalent salt, 0.01 M bivalent salt, "
            "20 percent formamide): "
        )
        temp = tmthreshold(int(t1), 0)
        if temp:
            while not success_t:
                t2 = input(
                    "The upper threshold for target Tm\n"
                    "(0.1 uM oligo conc., 0.075 M monovalent salt, "
                    "0.01 M bivalent salt, "
                    "20 percent formamide): "
                )
                success_t = tmthreshold(int(t2), int(t1))
                print(f"Received Tm threshold inputs: {t1}, {t2}")

    while not success_n:
        n = input("Number of probes per gene (skip by pressing Enter): ")
        if len(n):
            success_n = nprobes(int(n))
        else:
            success_n = True
        print(f"Received number of probes per gene input: {n}")
    print(f"Species: {species}")
    formatrefseq.blastdb(species)
    # find hits if no target sequence is given
    if not success_f:
        # find genes in the database
        hits = retrieveseq.querygenes(genes, species)

        # ensembl hits come with a mask per gene, and synonyms were already tried
        ensembl = config.reference_transcriptome == "ensembl"
        found = hits[0] if ensembl else hits
        nohit = [i for i in range(len(genes)) if len(found[i]) == 0]
        if len(nohit):
            with open(
                os.path.join(outdir, "0.AcronymNotFound_" + t + ".txt"), "w"
            ) as f:
                for i in nohit[::-1]:
                    # try to convert gene acronyms using Ensembl dictionary
                    translated_id = (
                        None if ensembl else get_gene_synonyms(species, genes[i])
                    )
                    newhit = (
                        retrieveseq.querygenes([translated_id], species)[0]
                        if translated_id is not None
                        else []
                    )
                    if len(newhit):
                        f.write(
                            "%s -> %s (Ensembl synonym, please make sure this is "
                            "the intended gene)\n" % (genes[i], translated_id)
                        )
                        genes[i] = translated_id
                        hits[i] = newhit
                    else:
                        f.write("%s\n" % genes[i])
                        print(f"WARNING {genes[i]}: not found in the database")
                        del genes[i]  # remove genes that are not found
                        del linkers[i]
                        del found[i]
                        if ensembl:
                            del hits[1][i]
            if not genes:
                raise ValueError(
                    "None of the requested genes are in the database, see "
                    f"0.AcronymNotFound_{t}.txt"
                )

        # find sequences (MSA included if multiple variants)
        headers, basepos, sequences, msa, nocommon, variants = retrieveseq.findseq(
            genes, hits, outdir_temp
        )

        # genes that have no common sequence among all variants
        nocommon = [c for c, i in enumerate(genes) if i in nocommon]
        if len(nocommon):
            with open(
                os.path.join(outdir, "0.NoConsensusSequence_" + t + ".txt"), "w"
            ) as f:
                for i in nocommon[::-1]:
                    f.write("%s\n" % genes[i])
                    del genes[i]  # remove genes that are not found
                    del linkers[i]
                    del hits[i]
                    del variants[i]

        idxmsa = [c for c, i in enumerate(genes) if i in msa]
        geneorder = [c for c, i in enumerate(genes) if i not in msa]
        [geneorder.append(i) for i in idxmsa]
        linkers = [linkers[i] for i in geneorder]
        genes = [genes[i] for i in geneorder]
        full_variants = variants.copy()
        variants = [variants[i] for i in geneorder]

        # replicates variants so that they match headers_wpos
        variants_matching_sequence = []
        if config.reference_transcriptome == "ensembl":
            variants_matching_sequence = [
                full_variants
            ]  # the reason being: we don't want to exclude the rest as targets
        else:
            for c, i in enumerate(variants):
                if isinstance(basepos[c][0], int):
                    variants_matching_sequence.append(i)
                else:
                    for j in range(0, len(basepos[c])):
                        variants_matching_sequence.append(i)

        # write found sequences to output file
        with open(os.path.join(outdir, "1.InputSeq_" + t + ".fasta"), "w") as f:
            for i, base in enumerate(basepos):
                if isinstance(base[0], int):  # no variants found
                    f.write("%s, %d to %d\n" % (headers[i], base[0] + 1, base[1] + 1))
                    f.write("%s\n\n" % sequences[i])
                else:  # more than one variants found
                    for j, subbase in enumerate(base):
                        f.write(
                            "%s, %d to %d\n"
                            % (headers[i], subbase[0] + 1, subbase[1] + 1)
                        )
                        f.write("%s\n\n" % sequences[i][j])
        temp = readfastafile.readfasta(
            os.path.join(outdir, "1.InputSeq_" + t + ".fasta")
        )
        headers_wpos = temp[1]
        sequences = temp[2]

    # write an overview log file
    with open(
        os.path.join(outdir, "log_" + outdir_temp.split("TempFolder")[1] + ".txt"), "w"
    ) as f:
        f.write("Multiple padlock design v1\nDate and time: %s\n" % outdir_temp[-14:])
        f.write("Species: %s\n" % species)
        f.write("Output directory: %s\n" % outdir)
        f.write("Padlock arm length: %s nt\n" % armlen)
        f.write("Space between targets: %s nt\n" % interval)
        f.write("Target Tm range: %d to %d after adjustment\n" % (int(t1), int(t2)))
        f.write("Number of probes per gene: %s\n" % n)
        if not success_f:
            f.write("Input file: %s\n" % genefile)
            f.write("Unique gene acronyms found: %d\n" % (len(genes) + len(nocommon)))
            f.write(
                "Number of genes not found in the corresponding database: %d\n"
                % len(nohit)
            )
            f.write("Number of genes with multiple sequence variants: %d\n" % len(msa))
            f.write(
                "Number of genes with no common sequence after msa: %d\n"
                % len(nocommon)
            )
            # GENCODE tag outcome, so a gene lost to the tag filter is visible
            # here rather than only as a missing output directory
            f.write(
                "GENCODE tag requested: %s\n"
                % getattr(config, "gencode_transcript_tag", "basic")
            )
            fellback = retrieveseq.tag_fallbacks
            f.write(
                "Number of genes needing a broader GENCODE tag: %d\n" % len(fellback)
            )
            for g, used in sorted(fellback.items()):
                f.write("  %s -> %s\n" % (g, used))
            f.write(
                "Number of genes with no variant carrying any GENCODE tag: %d\n"
                % len(retrieveseq.tag_failures)
            )
            for g in sorted(retrieveseq.tag_failures):
                f.write("  %s (no allowed variants, no probes)\n" % g)
        else:
            f.write("Input file: %s\n" % seqfile)
            f.write(
                "Number of sequences processed from the input file: %d\n" % len(headers)
            )
    return (
        (species, int(armlen), int(interval), int(t1), int(t2), n, int(totallen)),
        (outdir, outdir_temp, input_type),
        (genes, linkers, headers, variants),
        (basepos, headers_wpos, sequences, variants_matching_sequence),
    )


def checkformat(headers):
    fmt = "NCBI"
    c = 0
    while fmt == "NCBI" and c < len(headers):
        if headers[c][:3] != ">gi" and headers[c][3] != "_":
            fmt = "Unknown"
        else:
            c += 1
    return fmt
