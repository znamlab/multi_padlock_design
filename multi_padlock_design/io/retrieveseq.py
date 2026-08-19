# retrieve sequence if not given for probe design
# for multi_padlock_design
# Xiaoyan, 2016-8-4


import os
import re

import pandas as pd
import yaml
from Bio import SeqIO

import multi_padlock_design.config as config
from multi_padlock_design.io.formatrefseq import fastadb
from multi_padlock_design.io.gene_utils import get_gene_synonyms
from multi_padlock_design.msa import parmsa

Acronyms = []
Seq = []
Headers = []
Gencode = []
Blacklist = {}

# GENCODE transcript tags that can be used to restrict a gene's variants.
# "basic" is GENCODE Basic, "GENCODE_Primary" is GENCODE Primary and
# "Ensembl_canonical" is the Ensembl canonical transcript. See
# config.gencode_transcript_tag.
GENCODE_TAGS = ("basic", "GENCODE_Primary", "Ensembl_canonical")

# Same tags ordered narrowest to broadest. When no variant of a gene carries the
# requested tag, the per-gene fallback widens along this order rather than
# leaving the gene with no variants (see config.gencode_tag_fallback).
GENCODE_TAG_BREADTH = ("Ensembl_canonical", "GENCODE_Primary", "basic")

# Populated by querygenes so checkinput can report it: {gene: tag actually used}
# for genes that needed a wider tag, and the genes that had no tagged variant.
tag_fallbacks = {}
tag_failures = []

# distinguishes "argument not given" from an explicit tag=None (no filtering)
_UNSET = object()


def loaddb(species):
    """Load formatted RefSeq header and sequence files"""
    global Acronyms
    global Headers
    global Seq
    global Gencode
    global Blacklist

    try:
        fastadir = os.path.join(config.BASE_DIR, config.reference_transcriptome)
        if getattr(config, "reference_transcriptome", "").lower() == "refseq":
            # Expect config.fasta_pre_suffix_refseq = (prefix, suffix),
            # config.fasta_filenum_refseq = int
            pre_suf = getattr(config, "fasta_pre_suffix_refseq", None)
            filenum = getattr(config, "fasta_filenum_refseq", None)
            acr_path = os.path.join(fastadir, species + ".acronymheaders.txt")
            if not os.path.isfile(acr_path):
                print("Processing fasta database files..")
                if (
                    isinstance(pre_suf, (list, tuple))
                    and len(pre_suf) == 2
                    and isinstance(filenum, int)
                ):
                    fastadb(
                        fastadir,
                        (pre_suf[0], pre_suf[1], filenum),
                        species,
                        source="refseq",
                        keep_nm_nr_only=True,
                    )
                else:
                    raise ValueError(
                        "Invalid RefSeq config: expected fasta_pre_suffix_refseq="
                        "(prefix, suffix) and fasta_filenum_refseq=int"
                    )

        elif getattr(config, "reference_transcriptome", "").lower() == "ensembl":
            files = [config.cdna_file]
            if hasattr(config, "extra_files") and config.extra_files:
                files += config.extra_files
            acr_path = os.path.join(fastadir, species + ".acronymheaders.txt")
            if not os.path.isfile(acr_path):
                print("Processing fasta database files..")
                fastadb(
                    fastadir,
                    files,
                    species,
                    source="ensembl",
                    keep_nm_nr_only=False,
                )

        # load database files
        with open(os.path.join(fastadir, species + ".acronymheaders.txt"), "r") as f:
            Acronyms = [line.rstrip("\n") for line in f]
        with open(os.path.join(fastadir, species + ".selectedheaders.txt"), "r") as f:
            Headers = [line.rstrip("\n") for line in f]
        with open(os.path.join(fastadir, species + ".selectedseqs.txt"), "r") as f:
            Seq = [line.rstrip("\n") for line in f]
        # unfiltered, with tags: querygenes applies the tag per gene so it
        # can fall back for a gene whose variants lack the requested tag
        Gencode = load_gencode(tag=None)
        Blacklist = load_blacklist()

    except FileNotFoundError:
        print("Cannot load fasta database due to mismatch in species.")


def select_variants(gencode, gene_id, tag=None, fallback=True):
    """Transcripts of one gene carrying `tag`, widening the tag if none do.

    Args:
        gencode (pd.DataFrame): unfiltered table from load_gencode(tag=None),
            with a `tags` column.
        gene_id (str): Ensembl gene id, as it appears in the GTF.
        tag (str | None): requested tag; None means take every transcript.
        fallback (bool): widen along GENCODE_TAG_BREADTH when the requested tag
            matches nothing for this gene.

    Returns:
        tuple[list[str], str | None, list[str]]: transcript ids, the tag they
        were selected by (None if the gene has no transcripts at all), and the
        tags that were tried in order.
    """
    rows = gencode[gencode["gene_id"] == gene_id]
    if rows.empty:
        return [], None, []
    if tag is None:
        return rows["transcript_id"].tolist(), None, [None]

    chain = [tag]
    if fallback and tag in GENCODE_TAG_BREADTH:
        chain = list(GENCODE_TAG_BREADTH[GENCODE_TAG_BREADTH.index(tag):])

    tried = []
    for candidate in chain:
        tried.append(candidate)
        keep = rows[rows["tags"].apply(lambda tags: candidate in tags)]
        if not keep.empty:
            return keep["transcript_id"].tolist(), candidate, tried
    return [], None, tried


def querygenes(genes, species):
    """Find genes from a database"""
    # species check performed in func. keyboardinput
    global Acronyms
    global Headers
    global Seq

    # load specified database
    loaddb(species)

    def get_ensembl_id(header):
        match = re.search(r"gene:([^ ]+)", header)
        if match:
            return match.group(1)
        return None

    hits = []
    if config.reference_transcriptome == "ensembl":
        global tag_fallbacks
        global tag_failures
        tag_fallbacks = {}
        tag_failures = []
        requested_tag = getattr(config, "gencode_transcript_tag", "basic")
        fallback = getattr(config, "gencode_tag_fallback", True)
        masks = []
        print(f"filtering by GENCODE tag {requested_tag!r} and blacklist")
        for gene in genes:
            orig_gene = gene
            if gene not in Acronyms:
                translated_id = get_gene_synonyms(
                    config.species, gene
                )  # Correct gene name if possible
                if translated_id not in Acronyms:
                    hits.append([])
                    masks.append([])
                    continue
                else:
                    gene = translated_id
            # get ensembl ID: exact match on gene symbol (Acronyms is index-aligned
            # with Headers), not a substring search, which can match unrelated
            # genes whose symbol contains this one (e.g. "Sst" in "Ssty2")
            ensembl_ID = next(
                get_ensembl_id(header)
                for i, header in enumerate(Headers)
                if Acronyms[i] == gene
            )
            print(f"Querying for {ensembl_ID}")
            # Pick this gene's variants by GENCODE tag, widening the tag for
            # this gene alone if nothing carries the requested one.
            allowed_variants, tag_used, tried = select_variants(
                Gencode, ensembl_ID, requested_tag, fallback
            )
            if tag_used != requested_tag:
                if allowed_variants:
                    tag_fallbacks[orig_gene] = tag_used
                    print(
                        f"WARNING {orig_gene} ({ensembl_ID}): no variant carries "
                        f"tag {requested_tag!r}, falling back to {tag_used!r} "
                        f"(tried {tried})"
                    )
                else:
                    tag_failures.append(orig_gene)
                    print(
                        f"WARNING {orig_gene} ({ensembl_ID}): no variant carries "
                        f"any of the tags {tried}, so this gene has no allowed "
                        f"variants and will produce no probes"
                    )
            supporting_evidence = Gencode[
                Gencode["transcript_id"].isin(allowed_variants)
            ]["transcript_support_level"].tolist()
            print(
                f"allowed variants ({tag_used!r}): {allowed_variants},"
                f" supporting evidence: {supporting_evidence} (1 is best)"
            )
            # user-curated variants to exclude regardless of GENCODE annotation
            blacklisted_variants = set(Blacklist.get(orig_gene, []))
            if blacklisted_variants:
                print(f"blacklisted variants for {orig_gene}: {blacklisted_variants}")
            # now form the list of all variants and provide a mask
            hit = [
                c
                for c, header in enumerate(Headers)
                if get_ensembl_id(header) == ensembl_ID
            ]  # variant search now happens via exact ensembl ID match, not substring
            # filter hits by allowed variants and remove blacklisted ones.
            # One mask per gene: the mask used to be built inside this loop but
            # returned outside it, so every gene was masked with the last gene's
            # mask (harmless only because jobs process a single gene).
            masks.append(
                [
                    (Headers[h].split()[0][1:] in allowed_variants)
                    and (Headers[h].split()[0][1:] not in blacklisted_variants)
                    for h in hit
                ]
            )
            hits.append(hit)

        return (hits, masks)

    else:
        for gene in genes:
            if gene not in Acronyms:
                hits.append([])
            else:
                hit = [c for c, header in enumerate(Acronyms) if header == gene]
                hits.append(hit)

    return hits


def findseq(genes, hits, dirname):
    """Find target sequences, if multiple variants are found, call MSA"""
    global Acronyms
    global Headers
    global Seq

    targets = []
    headers = []
    basepos = []
    msa = []
    nocommon = []
    variants = []

    headersMSA = []

    if config.reference_transcriptome == "ensembl":
        hits, hitmask = hits[0], hits[1]

    for c, hit in enumerate(hits):
        if len(hit) == 1:  # only one variant
            targets.append(Seq[hit[0]])
            headers.append(Headers[hit[0]])
            basepos.append([0, len(Seq[hit[0]]) - 1])
            variants.append(Headers[hit[0]][1:].split(".", 1)[0])
            file = (
                dirname + "/" + genes[c] + "_variants.fasta"
            )  # makes it easier to map properly the target
            # if all sets of variants are written down
            with open(file, "w") as f:
                f.write("%s\n" % headers[0])
                f.write("%s\n\n" % targets[0])
            full_variants = (
                variants  # no filtering happened, since there's only one variant
            )
        else:  # more than ona variant
            msa.append(genes[c])
            tempheader = []
            file = dirname + "/" + genes[c] + "_variants.fasta"
            with open(file, "w") as f:
                full_variants = []
                for multi in hit:
                    f.write("%s\n" % Headers[multi])
                    f.write("%s\n\n" % Seq[multi])
                    full_variants.append(Headers[multi][1:].split(".", 1)[0])
            if (
                config.reference_transcriptome == "ensembl"
            ):  # only keep variants that pass the GENCODE mask
                # and have not been blacklisted by the user
                hit = [h for i, h in enumerate(hit) if hitmask[c][i]]
                if len(hit) == 1:
                    msa = []  # we CLUSTAL as a function of the filtered variants
                    targets.append(Seq[hit[0]])
                    headers.append(Headers[hit[0]])
                    basepos.append([0, len(Seq[hit[0]]) - 1])
                file = dirname + "/" + genes[c] + "_allowed_variants.fasta"
                with open(file, "w") as f:
                    for multi in hit:
                        f.write("%s\n" % Headers[multi])
                        f.write("%s\n\n" % Seq[multi])
                        tempheader.append(Headers[multi])
                headersMSA.append(tempheader)
                variants.append([i[1:].split(".", 1)[0] for i in tempheader])
            else:  # Clustal on all variants, no filter
                for multi in hit:
                    tempheader.append(Headers[multi])
                headersMSA.append(tempheader)
                variants.append([i[1:].split(".", 1)[0] for i in tempheader])

    # run multiple sequence alignment if more than one variant is found for any gene
    if len(msa):
        # process each gene independently
        for gi, gene in enumerate(msa):
            # headers for all variants of this gene (written earlier)
            tempheader = headersMSA[gi]

            round_no = 1  # first run uses *_variants.fasta / .aln / .dnd

            def fasta_for_round(r: int) -> str:
                if config.reference_transcriptome == "ensembl":
                    return (
                        f"{dirname}/{gene}_allowed_variants.fasta"
                        if r == 1
                        else f"{dirname}/{gene}_allowed_variants_round{r}.fasta"
                    )
                return (
                    f"{dirname}/{gene}_variants.fasta"
                    if r == 1
                    else f"{dirname}/{gene}_variants_round{r}.fasta"
                )

            def dnd_for_round(r: int) -> str:
                if config.reference_transcriptome == "ensembl":
                    return (
                        f"{dirname}/{gene}_allowed_variants.dnd"
                        if r == 1
                        else f"{dirname}/{gene}_allowed_variants_round{r}.dnd"
                    )
                return (
                    f"{dirname}/{gene}_variants.dnd"
                    if r == 1
                    else f"{dirname}/{gene}_variants_round{r}.dnd"
                )

            # how many variants do we currently have?
            n_left = sum(1 for _ in SeqIO.parse(fasta_for_round(round_no), "fasta"))

            while True:
                # run MSA for this gene only
                # (pass [gene] so continuemsa handles one job)
                out = parmsa.continuemsa(
                    dirname,
                    [gene],
                    round=None if round_no == 1 else round_no,
                    reset=True,
                )
                # out = (Names, BasePos, Seqs)
                # each is length 1 because we passed [gene]
                name_c, basepos_c, seqs_c = out[0][0], out[1][0], out[2][0]

                if len(basepos_c):  # consensus found
                    # pick the header that matches the first sequence used by ClustalW
                    # (the code relies on matching by substring of the chosen name)
                    chosen = [h for h in tempheader if name_c in h]
                    if not chosen:
                        # fallback: just take the first header if matching fails
                        chosen = [tempheader[0]]
                    headers.append(chosen[0])
                    basepos.append(basepos_c)
                    targets.append(seqs_c)
                    break

                # no consensus: stop if ≤ 2 variants remain
                if n_left <= 2:
                    nocommon.append(gene)
                    break

                # drop one outgroup and try again
                print(
                    f"[{gene}] No consensus, removing outgroup"
                    f" (round {round_no} -> {round_no+1})"
                )
                treefile = dnd_for_round(round_no)
                outgroup = parmsa.find_outgroup(treefile)

                in_fa = fasta_for_round(round_no)
                round_no += 1
                parmsa.remove_outgroup(in_fa, outgroup, round=round_no)

                # update remaining variants
                n_left = sum(1 for _ in SeqIO.parse(fasta_for_round(round_no), "fasta"))

    if config.reference_transcriptome == "ensembl":
        # update variants to blast against all variants later
        variants = full_variants

    print("MSA finished across genes.")

    return headers, basepos, targets, msa, nocommon, variants


def load_blacklist():
    """Load user-curated per-gene transcript blacklist, if configured"""
    path = getattr(config, "blacklist_variant_path", None)
    if not path or not os.path.isfile(path):
        return {}
    with open(path, "r") as f:
        data = yaml.safe_load(f) or {}
    return {gene: (variants or []) for gene, variants in data.items()}


def load_gencode(tag=_UNSET):
    """Load the transcripts of config.gencode_file, filtered by GENCODE tag.

    Args:
        tag (str | None): keep only transcripts carrying this tag, one of
            GENCODE_TAGS. None keeps every transcript in the file. Defaults to
            config.gencode_transcript_tag.

    Returns:
        pd.DataFrame: gene_id, transcript_id, transcript_support_level.
    """
    if tag is _UNSET:
        tag = getattr(config, "gencode_transcript_tag", "basic")
    if tag is not None and tag not in GENCODE_TAGS:
        raise ValueError(
            f"gencode_transcript_tag must be one of {GENCODE_TAGS} or None, "
            f"got {tag!r}"
        )
    # tags only ever appear in the attributes column, so a substring test is
    # enough and avoids a regex per line over a ~700MB file
    needle = None if tag is None else 'tag "%s"' % tag

    def extract_features(line, feature):
        match = re.search(rf'{feature} "([^"]+)"', line)
        if match:
            return match.group(1)
        return None

    gene_ids = []
    transcript_ids = []
    transcript_support_levels = []
    tags = []
    n_transcripts = 0

    with open(config.gencode_file, "r") as f:
        for line in f:
            if line.startswith("#") or line.split("\t")[2] != "transcript":
                continue  # skip header lines and gene lines
            n_transcripts += 1
            if needle is not None and needle not in line:
                continue
            line = line.strip()
            gene_id = extract_features(line, "gene_id")
            transcript_id = extract_features(line, "transcript_id")
            transcript_support_level = extract_features(
                line, "transcript_support_level"
            )
            if gene_id or transcript_id:
                gene_ids.append(gene_id)
                transcript_ids.append(transcript_id)
                transcript_support_levels.append(transcript_support_level)
                # keep every tag so the per-gene fallback can widen the choice
                # without re-reading this file
                tags.append(frozenset(re.findall(r'tag "([^"]+)"', line)))

    gencode = pd.DataFrame(
        {
            "gene_id": gene_ids,
            "transcript_id": transcript_ids,
            "transcript_support_level": transcript_support_levels,
            "tags": tags,
        }
    )
    print(
        f"GENCODE tag {tag!r}: kept {len(gencode)}/{n_transcripts} transcripts "
        f"from {os.path.basename(config.gencode_file)}"
    )
    if not len(gencode):
        raise ValueError(
            f"No transcript in {config.gencode_file} carries the tag {tag!r}"
        )
    return gencode
