# for multi_padlock_design
# Xiaoyan, 2018

import ast
import glob
import os
import random
import re
import warnings
from collections import Counter
from difflib import SequenceMatcher

import pandas as pd
from Bio import SeqIO

import multi_padlock_design.config as config
from multi_padlock_design.io import createoutput
from multi_padlock_design.select_probes.screenseq import chopseq


def correctpos(basepos, targets, targetpos, notMapped, mapTmlist, Tm, siteChopped):
    """Correct fragment coordinates to full length mRNA coordinates"""
    targetposnew = []
    Tmnew = []
    notMappednew = []
    targetsnew = []
    c = -1
    for base in basepos:
        if isinstance(base[0], int):  # only one variant
            c += 1
            targetsnew.append(targets[c])
            targetposnew.append(targetpos[c])
            notMappednew.append(notMapped[c])
            subTm = [tm for i, tm in enumerate(Tm[c]) if i in siteChopped[c]]
            Tmnew.append([subTm[i] for i in mapTmlist[c]])
        else:
            temptargets = []
            temppos = []
            tempnomap = []
            temptm = []

            for subbase in base:
                c += 1
                temptargets = temptargets + targets[c]
                for i, pos in enumerate(targetpos[c]):
                    temppos.append(targetpos[c][i] + subbase[0])
                for i, pos in enumerate(notMapped[c]):
                    tempnomap.append(notMapped[c][i] + subbase[0])
                subTm = [tm for i, tm in enumerate(Tm[c]) if i in siteChopped[c]]
                temptm = temptm + [subTm[i] for i in mapTmlist[c]]

            targetsnew.append(temptargets)
            targetposnew.append(temppos)
            notMappednew.append(tempnomap)
            Tmnew.append(temptm)

        # cast any numpy scalars to plain ints for prettier printing
        non_numpyint_not_mapped = [
            [int(x) for x in sublist] for sublist in notMappednew
        ]
        print(f"Not mapped after position correction: {non_numpyint_not_mapped}")

    return targetsnew, targetposnew, notMappednew, Tmnew


def _build_padlock(probe, armlength, linker1, barcode, linker2, identifier=""):
    """Assemble one padlock string from a target sequence and backbone parts.

    Structure (5'->3'):
    ``armB + linker1 + barcode + identifier + linker2 + armA`` where
    ``armB = probe[armlength:]`` and ``armA = probe[0:armlength]``. The per-probe
    ``identifier`` sits between the barcode and the downstream linker; it is the
    empty string when no identifier is used.
    """
    return (
        probe[armlength:]
        + linker1
        + barcode
        + identifier
        + linker2
        + probe[0:armlength]
    )


def assembleprobes(targets, genepars, armlength, identifiers=None):
    """Fill backbone sequences.

    Args:
        targets (list): per-gene list of target sequences.
        genepars (tuple): gene parameters; ``genepars[1]`` holds per-gene linkers.
        armlength (int): padlock arm length.
        identifiers (list, optional): per-gene list of per-probe identifier codes
            (``identifiers[c][j]``). When provided, each code is inserted between
            the barcode and the downstream linker. With ``None`` (default) the
            assembled probes are unchanged.
    """
    linkers = genepars[1]
    Padlocks = []
    for c, probes in enumerate(targets):
        try:
            linker1 = linkers[c][0]
            linker1[0]
        except Exception:
            linker1 = "ATCGTCGGACTGTAGAACTCTGAACCTGTCG"

        try:
            barcode = linkers[c][1]
            barcode[0]
        except Exception:
            barcode = "NNNNNNNNNN"

        try:
            linker2 = linkers[c][2]
            linker2[0]
        except Exception:
            linker2 = "CT"

        padlocks = []
        for j, probe in enumerate(probes):
            ident = identifiers[c][j] if identifiers is not None else ""
            padlocks.append(
                _build_padlock(probe, armlength, linker1, barcode, linker2, ident)
            )

        Padlocks.append(padlocks)
    return Padlocks


def assign_identifiers(targets, codes, robust_size, headers=None):
    """Assign a per-probe identifier to each probe within every gene.

    For each gene, the first ``k`` codes (``k`` = number of probes) are assigned
    in order. Genes with at most ``robust_size`` probes get error-robust codes;
    genes that exceed it still get unique codes (distance-1) but a warning is
    emitted. A gene with more probes than available codes raises ``ValueError``.

    Args:
        targets (list): per-gene list of final target/probe sequences.
        codes (Sequence[str]): ordered identifier set (robust tier first).
        robust_size (int): size of the leading error-robust tier.
        headers (list, optional): per-gene names used in warning/error messages.

    Returns:
        list: per-gene list of per-probe identifier codes (``identifiers[c][j]``).
    """

    def name(i):
        if headers is not None and i < len(headers):
            return str(headers[i]).split()[0].lstrip(">")
        return f"gene_{i}"

    over_capacity = []
    degraded = []
    identifiers = []
    for i, probes in enumerate(targets):
        k = len(probes)
        if k > len(codes):
            over_capacity.append((name(i), k))
        elif k > robust_size:
            degraded.append((name(i), k))
        identifiers.append(list(codes[:k]))

    if over_capacity:
        details = ", ".join(f"{n} ({k} probes)" for n, k in over_capacity)
        raise ValueError(
            f"{len(over_capacity)} gene(s) need more padlock identifiers than the "
            f"{len(codes)} available: {details}. Lower the number of probes per "
            f"gene or use a longer identifier set."
        )
    if degraded:
        details = ", ".join(f"{n} ({k} probes)" for n, k in degraded)
        warnings.warn(
            f"{len(degraded)} gene(s) exceed the error-robust identifier tier of "
            f"{robust_size}; probes beyond it use distance-1 identifiers (still "
            f"unique but not error-robust): {details}.",
            stacklevel=2,
        )
    return identifiers


def removeunmapped(notmapped, targetpos, headers, targets, Tm, probes):
    for i, header in enumerate(headers):
        if len(notmapped[i]):
            for j in list(reversed(range(len(targetpos[i])))):
                if targetpos[i][j] in notmapped[i]:
                    del targets[i][j]
                    del Tm[i][j]
                    del targetpos[i][j]
                    del probes[i][j]
    return (probes, Tm, targetpos, targets)


def read_allowed_variant_map(tempdir):
    """Map each transcript id to every id in its gene's allowed-variant file.

    retrieveseq writes <gene>_allowed_variants.fasta holding the variants that
    survived the GENCODE tag and blacklist filters. Keying by transcript id
    avoids having to recover the gene name from a header, and avoids the
    ambiguity of globbing "*variants.fasta", which also matches the unfiltered
    <gene>_variants.fasta.
    """
    mapping = {}
    for path in glob.glob(os.path.join(tempdir, "*_allowed_variants.fasta")):
        with open(path) as f:
            ids = [line[1:].split()[0] for line in f if line.startswith(">")]
        for tid in ids:
            mapping[tid] = ids
    return mapping


def cds_coordinates(transcript_ids, cds_file=None, cdna_file=None):
    """CDS position of each requested transcript within its own cDNA.

    Returns {transcript_id: (cdna_seq, cds_start, cds_end)}. Transcripts whose
    CDS is not an exact substring of their cDNA are omitted: that happens when
    the CDS is padded with N for an incomplete annotation, and the position
    cannot be located.
    """
    wanted = set(transcript_ids)
    if not wanted:
        return {}

    def load(path):
        out, tid, buf = {}, None, []
        with open(path) as f:
            for line in f:
                if line.startswith(">"):
                    if tid in wanted:
                        out[tid] = "".join(buf)
                    tid, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
        if tid in wanted:
            out[tid] = "".join(buf)
        return out

    cdna = load(cdna_file or config.cdna_file)
    cds = load(cds_file or config.cds_file)
    coords = {}
    padded = []
    for tid, seq in cdna.items():
        cds_seq = cds.get(tid)
        if not cds_seq:
            continue
        located = locate_cds(seq, cds_seq)
        if located is None:
            continue
        if "N" in cds_seq:
            padded.append(tid)
        coords[tid] = (seq, located[0], located[1])
    if padded:
        print(
            f"CDS located after stripping N padding (incomplete annotation, "
            f"no start and/or stop codon) for {len(padded)} transcript(s): "
            f"{sorted(padded)}"
        )
    return coords


HOMOPOLYMER_REASON = "contains 4-base homopolymer in padlock (AAAA/CCCC/GGGG/TTTT)"
DOWNSELECTED_REASON = "downselected to n per region"


def has_homopolymer(probe):
    """Whether a probe contains a run of four identical bases."""
    return any(base * 4 in probe for base in "ACGT")


def low_complexity_reason(target):
    """Why a target is too low in complexity to use, or None if it is fine.

    A target is rejected for a run of five identical bases, for a 10-nt window
    (stepping by 5) made of at most two different bases, or when its most
    frequent doublet (read in steps of 2) occurs at least four times and is a
    non-homopolymer doublet repeated four times in a row.
    """
    if any(base * 5 in target for base in "ACGT"):
        return ">=5 identical base run in target"
    if any(len(set(window)) <= 2 for window in chopseq(target, 10, 5)):
        return "low complexity in 10-mer window (<=2 unique bases)"
    counts = Counter(chopseq(target, 2, 2))
    top = max(counts.values(), default=0)
    if top >= 4 and any(
        count == top
        and doublet not in ("AA", "CC", "GG", "TT")
        and doublet * 4 in target
        for doublet, count in counts.items()
    ):
        return "repeated non-homopolymer doublet x4 in target"
    return None


def pick_candidates(indices, tier, n, rng=random):
    """Choose up to n candidates, best tier first and at random within a tier.

    Args:
        indices (list): positions of the candidates to choose among.
        tier (list): per-position grade, lower is better; None is never chosen.
        n (int): maximum number to choose.
        rng: source of randomness with a ``shuffle`` method.

    Returns:
        list: the chosen positions.
    """
    pool = [c for c in indices if tier[c] is not None]
    rng.shuffle(pool)
    # the sort is stable, so the shuffled order survives within each tier
    pool.sort(key=lambda c: tier[c])
    return pool[:n]


def selectprobes(n, finals, headers, armlength, outpars):
    """Prioritize probes with no homopolymer sequences and
    choose randomly n candidates per region

    Args:
        n (int): number of probes per region
        finals (list): list of final probes
        headers (list): list of headers
        armlength (int): arm length
        outpars (list): list of output parameters

    Returns:
        probes (list): list of final probes
        Tm (list): list of Tm values
        targetpos (list): list of target positions
        targets (list): list of targets
        filtered_regions (list): list of binding regions
    """
    input_type = outpars[2]
    tempdir = outpars[1]

    # Allowed variants per transcript and their CDS coordinates, resolved once:
    # find_start_end_sites reparses both Ensembl fastas on every call, which is
    # far too slow to do per gene, let alone per variant.
    use_annotation = bool(getattr(config, "annotation_file", None))
    allowed_variants, cds_coords = {}, {}
    if not use_annotation and input_type in ("fasta", "csv"):
        allowed_variants = read_allowed_variant_map(tempdir)
        needed = set()
        for hdr in headers:
            tid = hdr.split()[0].lstrip(">")
            needed.update(allowed_variants.get(tid, [tid]))
        cds_coords = cds_coordinates(needed)
        print(
            f"Resolved CDS coordinates for {len(cds_coords)}/{len(needed)} "
            f"allowed variants"
        )

    probes = finals[0]
    Tm = finals[1]
    targetpos = finals[2]
    targets = finals[3]
    filtered_regions = [0] * len(headers)
    print(f"Probes: {probes}")
    print(f"Headers: {headers}")
    print(f"Tm Values: {Tm}")
    print(f"Target Positions: {targetpos}")
    print(f"Targets: {targets}")
    print(f"Filtered Regions: {filtered_regions}")

    for i, header in enumerate(headers):
        first = header.split()[0]  # take the first token
        header = first.lstrip(">")  # only strip '>' if it exists
        drops = {}  # reason -> count, summarised in the log at the end
        createoutput.logmessage(
            outpars,
            f"--- selection: {header} ({len(targetpos[i])} candidates from "
            f"5.ProbesDBMappable)",
        )
        # Compute probe binding end positions for classification. The length
        # comes from the target itself rather than from 2 * armlength: the SNAIL
        # geometry is padlock + gap + primer (config.snail_target_len), so
        # armlength no longer describes the footprint and the end would be short
        # by the difference, misclassifying probes that only just reach the CDS.
        target_end = [
            pos + len(tgt) for pos, tgt in zip(targetpos[i], targets[i])
        ]
        regions = []

        # use config.annotation_file (cds/utr3) instead of Ensembl cds/cdna files
        # Use getattr to avoid AttributeError if annotation_file is not set on config
        if getattr(config, "annotation_file", None):
            anno_df = pd.read_csv(config.annotation_file)
            row = None
            if anno_df is not None and len(targetpos[i]) > 0:
                print("Annotation DataFrame found.")
                # Prefer exact match on gene_symbol column
                # fall back to gene_name/name if needed
                subset = None
                print(f"Header: {header}")
                if "gene_symbol" in anno_df.columns:
                    subset = anno_df[anno_df["gene_symbol"] == header]
                if (subset is None or subset.empty) and "gene_name" in anno_df.columns:
                    subset = anno_df[anno_df["gene_name"] == header]
                if (subset is None or subset.empty) and "name" in anno_df.columns:
                    subset = anno_df[anno_df["name"] == header]
                # If no symbol available or still no match, leave row as None
                if subset is not None and not subset.empty:
                    row = subset.iloc[0]
            else:
                print("No Annotation DataFrame found.")
            if row is None:
                print("row is None")
                # Cannot classify without a match
                regions = [None] * len(targetpos[i])
            else:
                # Parse CDS tuple "(start, end)";
                # 3'UTR available but not needed for classification
                cds_tuple = None
                try:
                    val = row["cds"]
                    if pd.notna(val):
                        cds_tuple = ast.literal_eval(str(val))
                except Exception:
                    cds_tuple = None

                if isinstance(cds_tuple, (list, tuple)) and len(cds_tuple) >= 2:
                    cds_start, cds_end = int(cds_tuple[0]), int(cds_tuple[1])
                    for index, pos in enumerate(targetpos[i]):
                        reg = classify_region(
                            pos, target_end[index], cds_start, cds_end
                        )
                        # There is no 5'UTR when using the annotation file:
                        # strip any "5'UTR" labels; if nothing remains,
                        # treat as unclassified.
                        if isinstance(reg, list):
                            reg = [r for r in reg if r != "5'UTR"]
                            reg = reg if len(reg) else None
                        regions.append(reg)
                else:
                    regions = [None] * len(targetpos[i])

        elif input_type in ("fasta", "csv"):
            # Classify against the transcript this design sequence came from.
            # targetpos is already in that transcript's frame: for a single
            # variant the design sequence *is* the transcript, and for a gene
            # designed against a ClustalW consensus of several allowed variants
            # correctpos has already shifted block-local positions by basepos.
            # No alignment is needed, and none should be attempted -- a longest
            # common substring silently returns a short match at an arbitrary
            # position when the target is absent from the reference.
            #
            # A probe is accepted if it lands in an allowed region in ANY of the
            # gene's allowed variants, because a stretch that is conserved
            # between isoforms can be CDS in one and 3'UTR in another. Regions
            # are therefore reported as the union over the variants that contain
            # the probe.
            variants = allowed_variants.get(header, [header])
            createoutput.logmessage(
                outpars,
                f"    classifying against {len(variants)} allowed variant(s): "
                f"{', '.join(variants)}",
            )
            per_probe = {}
            for vid in variants:
                coords = cds_coords.get(vid)
                if coords is None:
                    createoutput.logmessage(
                        outpars,
                        f"    no usable CDS coordinates for {vid}: its CDS is "
                        f"not in its cDNA even after stripping any N padding, "
                        f"so this variant is skipped",
                    )
                    continue
                ref, cds_start, cds_end = coords
                for index, pos in enumerate(targetpos[i]):
                    target = targets[i][index]
                    if vid == header:
                        probe_start = pos  # already in this transcript's frame
                    else:
                        probe_start = ref.find(target)
                        if probe_start < 0:
                            continue  # this isoform does not contain the probe
                    reg = classify_region(
                        probe_start, probe_start + len(target), cds_start, cds_end
                    )
                    if reg:
                        per_probe.setdefault(index, set()).update(reg)
            regions = [
                sorted(per_probe[index]) if index in per_probe else None
                for index in range(len(targetpos[i]))
            ]
            if not any(regions):
                createoutput.logmessage(
                    outpars,
                    f"    WARNING no allowed variant of {header} yielded CDS "
                    f"coordinates, so every candidate will be dropped as "
                    f"unclassified",
                )
        print(f"Found Regions: {regions}")
        binding_regions = config.binding_regions
        # Keep only probes whose classified regions
        # intersect the allowed binding regions
        filtered_results = [
            (index, region)
            for index, region in enumerate(regions)
            if region and any(elem in binding_regions for elem in region)
        ]
        if filtered_results:
            filtered_indices, filtered_regions[i] = zip(*filtered_results)
            filtered_regions[i] = list(filtered_regions[i])
        else:
            filtered_indices, filtered_regions[i] = [], []

        # Log region-based drops (before applying the filter)
        prefilter_count = len(regions)
        if prefilter_count:
            allowed_set = set(binding_regions)
            kept_set = set(filtered_indices)
            for idx in range(prefilter_count):
                if idx in kept_set:
                    continue
                reg = regions[idx]
                reason = "unclassified region (no match to CDS/annotation)"
                if reg and not any(elem in allowed_set for elem in reg):
                    reason = (
                        f"region not allowed (region={reg}, "
                        f"allowed={binding_regions})"
                    )
                drops[reason] = drops.get(reason, 0) + 1
                createoutput.logmessage(
                    outpars,
                    f"    dropped (region filter) idx={idx} reason={reason}; "
                    f"pos={targetpos[i][idx] if idx < len(targetpos[i]) else 'NA'}; "
                    f"Tm={(Tm[i][idx] if idx < len(Tm[i]) else 'NA')}; "
                    f"probe={probes[i][idx] if idx < len(probes[i]) else 'NA'}",
                )

        # If nothing passed the region filter for this header, skip to next
        if not filtered_indices:
            createoutput.logmessage(
                outpars,
                f"    kept 0 of {prefilter_count}; "
                f"drops by reason: {drops if drops else 'none recorded'}",
            )
            # Clear this gene rather than leaving the candidates in place: the
            # region list is empty, so writeprobefile would raise IndexError
            # while writing a gene that has in fact lost every probe.
            probes[i], Tm[i], targetpos[i], targets[i] = [], [], [], []
            continue

        # Apply the region filter to probes, Tm, targetpos, targets
        probes[i] = [probes[i][j] for j in filtered_indices]
        Tm[i] = [Tm[i][j] for j in filtered_indices]
        targetpos[i] = [targetpos[i][j] for j in filtered_indices]
        targets[i] = [targets[i][j] for j in filtered_indices]

        # Group indices by region to select n per region bucket
        region_to_indices = {}
        for index, region in enumerate(filtered_regions[i]):
            region_key = tuple(region) if isinstance(region, list) else region
            region_to_indices.setdefault(region_key, []).append(index)

        # Grade every candidate once: 0 = clean, 1 = 4-base homopolymer in the
        # padlock, None = low-complexity target (never selected).
        complexity = [low_complexity_reason(target) for target in targets[i]]
        homopolymer = [has_homopolymer(probe) for probe in probes[i]]
        tier = [
            None if reason else int(homo)
            for reason, homo in zip(complexity, homopolymer)
        ]

        # Choose within each region, then rebuild the lists once. Nothing is
        # removed while regions are still being processed: deleting per region
        # shifted the positions that later regions had recorded, so they
        # selected among the wrong candidates.
        keep = set()
        for region, indices in region_to_indices.items():
            chosen = set(pick_candidates(indices, tier, n))
            keep |= chosen
            for j in indices:
                if j in chosen:
                    continue
                reasons = [HOMOPOLYMER_REASON] if homopolymer[j] else []
                # a usable candidate that was not chosen lost out to the n limit
                reasons.append(complexity[j] or DOWNSELECTED_REASON)
                for r in reasons:
                    drops[r] = drops.get(r, 0) + 1
                createoutput.logmessage(
                    outpars,
                    f"    dropped (selection) region={region} idx={j}; "
                    f"reason={'; '.join(reasons)}; pos={targetpos[i][j]}; "
                    f"Tm={Tm[i][j]}; probe={probes[i][j]}",
                )

        keep = sorted(keep)
        probes[i] = [probes[i][j] for j in keep]
        Tm[i] = [Tm[i][j] for j in keep]
        targetpos[i] = [targetpos[i][j] for j in keep]
        targets[i] = [targets[i][j] for j in keep]
        filtered_regions[i] = [filtered_regions[i][j] for j in keep]

        createoutput.logmessage(
            outpars,
            f"    kept {len(probes[i])} of {prefilter_count}; "
            f"drops by reason: {drops if drops else 'none'}",
        )

    return (probes, Tm, targetpos, targets, filtered_regions)


def locate_cds(cdna_seq, cds_seq):
    """Position of a CDS within its own cDNA, tolerating N padding.

    Ensembl pads the CDS of a 5'- or 3'-incomplete transcript with N so that its
    length stays a multiple of three and the reading frame is preserved from the
    first complete codon (GENCODE tags such transcripts cds_start_NF /
    mRNA_start_NF). Those Ns stand for bases that are not in the transcript at
    all, so a plain substring search for the padded CDS can never succeed. Strip
    the padding, locate the core, then put the offset back and clamp to the
    transcript: a CDS that begins before base 0 means the transcript has no
    5'UTR, which is exactly right for a model that starts mid-CDS.

    See docs/incomplete_cds_n_padding.md.

    Returns:
        tuple[int, int] | None: (cds_start, cds_end) in cDNA coordinates, or
        None if the CDS cannot be located even after stripping padding.
    """
    start = cdna_seq.find(cds_seq)
    if start >= 0:
        return start, start + len(cds_seq)

    core = cds_seq.strip("N")
    if not core or core == cds_seq:
        # nothing to strip, so the mismatch is not N padding
        return None
    start = cdna_seq.find(core)
    if start < 0:
        return None
    lead = len(cds_seq) - len(cds_seq.lstrip("N"))
    trail = len(cds_seq) - len(cds_seq.rstrip("N"))
    return max(start - lead, 0), min(start + len(core) + trail, len(cdna_seq))


def find_regions(cdna_seq, cds_seq):
    return locate_cds(cdna_seq, cds_seq)


# Function to parse a FASTA file and return a dictionary with metadata
def parse_fasta(file_path):
    sequences = {}
    metadata = {}
    for record in SeqIO.parse(file_path, "fasta"):
        sequences[record.id] = str(record.seq)
        header = record.description

        # Extract gene_symbol
        gene_symbol = ""
        if "gene_symbol:" in header:
            gene_symbol = header.split("gene_symbol:")[1].split()[0]

        # Extract transcript_biotype
        transcript_biotype = ""
        if "transcript_biotype:" in header:
            transcript_biotype = header.split("transcript_biotype:")[1].split()[0]

        # Extract description
        description = ""
        if "description:" in header:
            description = header.split("description:")[1].strip()

        metadata[record.id] = {
            "gene_symbol": gene_symbol,
            "transcript_biotype": transcript_biotype,
            "description": description,
        }
    return sequences, metadata


def find_start_end_sites(cds_file, cdna_file, transcript):
    """Load ensembl files and find start and end sites of CDS for each transcript.

    Args:
        cds_file (path): Path to the CDS ensemble file.
        cdna_file (path): Path to the cDNA ensembl file.
        transcript (str): Transcript ID to search for.

    Returns:
        DataFrame: DataFrame containing the start and end sites of the CDS for each
        transcript in the list.
    """
    cds_sequences, _ = parse_fasta(cds_file)
    cdna_sequences, cdna_metadata = parse_fasta(cdna_file)

    results = []
    for transcript_id, cdna_seq in cdna_sequences.items():
        if transcript_id in cds_sequences:
            cds_seq = cds_sequences[transcript_id]
            regions = find_regions(cdna_seq, cds_seq)
            if regions:
                start_cds, end_cds = regions
                metadata = cdna_metadata.get(transcript_id, {})
                result = {
                    "Transcript_ID": transcript_id,
                    "5'UTR_start": 0,
                    "CDS_start": start_cds,
                    "CDS_end": end_cds,
                    "3'UTR_end": len(cdna_seq),
                    "gene_symbol": metadata.get("gene_symbol", ""),
                    "transcript_biotype": metadata.get("transcript_biotype", ""),
                    "description": metadata.get("description", ""),
                }
                results.append(result)
    df = pd.DataFrame(results)

    # Filter the dataframe to only include the transcripts in transcript
    df = df[df["Transcript_ID"] == transcript]

    return df


def classify_region(target_start, target_end, cds_start, cds_end, include_5utr=True):
    """Classify probe binding regions based on startpos, endpos, cds_start, and cds_end

    Args:
        target_start (int): Start position of the probe binding region
        target_end (int): End position of the probe binding region
        cds_start (int): Start position of the CDS
        cds_end (int): End position of the CDS
        include_5utr (bool): If False, do not return "5'UTR"
        (used when annotation file lacks 5'UTR)
    """
    if (
        target_start is None
        or target_end is None
        or cds_start is None
        or cds_end is None
    ):
        return None

    if not include_5utr:
        # Treat pre-CDS-only binding as not classifiable
        # (since there's no 5'UTR in the annotation file)
        if target_end < cds_start:
            return None
        elif (target_start < cds_start) and (target_end <= cds_end):
            return ["CDS"]
        elif (target_start < cds_start) and (target_end > cds_end):
            return ["CDS", "3'UTR"]
        elif (target_start >= cds_start) and (target_end <= cds_end):
            return ["CDS"]
        elif (
            (target_start >= cds_start)
            and (target_start <= cds_end)
            and (target_end > cds_end)
        ):
            return ["CDS", "3'UTR"]
        elif target_start > cds_end:
            return ["3'UTR"]
        else:
            return None

    # include_5utr == True (original behavior)
    if target_end < cds_start:
        return ["5'UTR"]
    elif (target_start < cds_start) and (target_end <= cds_end):
        return ["5'UTR", "CDS"]
    elif (target_start >= cds_start) and (target_end <= cds_end):
        return ["CDS"]
    elif (target_start < cds_start) and (target_end > cds_end):
        return ["5'UTR", "CDS", "3'UTR"]
    elif (
        (target_start >= cds_start)
        and (target_start <= cds_end)
        and (target_end > cds_end)
    ):
        return ["CDS", "3'UTR"]
    elif target_start > cds_end:
        return ["3'UTR"]
    else:
        return None


def align_to_reference_variant(target_sequence, reference_variant_seq):
    # target_sequence = short probe
    # reference_variant_seq = long cDNA
    matcher = SequenceMatcher(None, reference_variant_seq, target_sequence)
    match = matcher.find_longest_match(
        0, len(reference_variant_seq), 0, len(target_sequence)
    )
    # check that the match fully matches? TODO
    return match.a, match.size, reference_variant_seq[match.a : match.a + match.size]


def get_gene_symbol(header):
    # Split by spaces
    parts = header.split()

    # Find the token that starts with "gene_symbol:"
    gene_symbol_field = next((p for p in parts if p.startswith("gene:")), None)

    # Extract the value after the colon
    if gene_symbol_field:
        gene_symbol = gene_symbol_field.split(":", 1)[1]
    else:
        gene_symbol = None

    return gene_symbol


def find_latest_variants_fasta(tempdir):
    # Look for files like variants_round3.fasta in the given directory
    pattern = os.path.join(tempdir, "*variants_round*.fasta")
    round_files = glob.glob(pattern)

    if round_files:
        print("found some variant files")

        # Extract round numbers using regex and pick the highest one
        def round_num(fpath):
            fname = os.path.basename(fpath)
            m = re.search(r"variants_round(\d+)\.fasta$", fname)
            return int(m.group(1)) if m else -1

        latest = max(round_files, key=round_num)
        print(f"picking latest: {latest}")

        with open(latest, "r") as f:
            lines = f.readlines()
            headers = [line.strip() for line in lines if line.startswith(">")]
            print(headers)
            variants = [h.lstrip(">").split()[0] for h in headers]

        return variants

    # Fallback: look for variants.fasta
    pattern = os.path.join(tempdir, "*variants.fasta")
    plain_files = glob.glob(pattern)
    try:
        plain_file = plain_files[0]
    except IndexError:
        print("No variant files found")
        return None
    if os.path.exists(plain_file):
        with open(plain_file, "r") as f:
            lines = f.readlines()
            headers = [line.strip() for line in lines if line.startswith(">")]
            print(headers)
            variants = [h.lstrip(">").split()[0] for h in headers]
        return variants


def find_cds_entries(cds_headers_file, gene_symbol):
    entries = []
    with open(cds_headers_file, "r") as f:
        lines = f.readlines()
        cds_headers = [line.strip() for line in lines]
    for header in cds_headers:
        if f"gene:{gene_symbol}" in header:
            entries.append(header)
    return entries


def get_cdna(transcript_id):
    """
    Return the cDNA sequence (as a string) for a given transcript ID
    from a multi-entry FASTA file.
    """
    for record in SeqIO.parse(config.cdna_file, "fasta"):
        if record.id == transcript_id:
            return str(record.seq)
    raise ValueError(f"Transcript ID {transcript_id} not found in {config.cdna_file}")
