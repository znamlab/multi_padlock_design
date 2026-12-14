# for multi_padlock_design
# Xiaoyan, 2017


import math
import multiprocessing
import os

import numpy as np

import multi_padlock_design.config as config
from multi_padlock_design.blast import readblast
from multi_padlock_design.io import createoutput


def chopseq(seq, window, step):
    """Moving window to chop target sequence

    Args:
        seq (str): sequence
        window (int): window size
        step (int): step size

    Returns:
        seqChopped (list): list of chopped sequences
    """
    seqChopped = []
    while len(seq) >= window:
        seqChopped.append(seq[0:window])
        seq = seq[step:]
    return seqChopped


def snailarmtms(seq, padlock_len=None, arm_gap=None):
    """Tm of the padlock and primer arms of one STARBARseq target window.

    The probes are DNA and the target is RNA, and the two arms are separate
    duplexes, so each is scored on its own with RNA/DNA nearest-neighbour
    values under config.snail_tm_conditions. There is no whole-window duplex
    in SNAIL chemistry, which is why this returns two numbers rather than one.

    Returns (tm_padlock, tm_primer), or (-99, -99) for a window that was
    filtered out upstream.
    """
    if seq is None:
        return -99, -99
    if padlock_len is None:
        padlock_len = config.snail_padlock_len
    if arm_gap is None:
        arm_gap = config.snail_arm_gap
    padlock = seq[0:padlock_len]
    primer = seq[padlock_len + arm_gap :]
    if len(padlock) < 2 or len(primer) < 2:
        return -99, -99
    # perfect on-target match, so the transcript and the design target are the
    # same sequence
    return (
        readblast.calc_tm_dna_rna(padlock, padlock),
        readblast.calc_tm_dna_rna(primer, primer),
    )


def calculatetm(seq):
    """Calculate Tm of a target candidate, nearest neighbor model"""
    # If seq failed to pass noHomo_listSeq filter, return -99 so seq can be skipped
    if seq is None:
        return -99
    NNlist = chopseq(seq, 2, 1)
    NNtable = [
        "AA",
        "AC",
        "AG",
        "AT",
        "CA",
        "CC",
        "CG",
        "CT",
        "GA",
        "GC",
        "GG",
        "GT",
        "TA",
        "TC",
        "TG",
        "TT",
    ]
    NNendtable = ["A", "C", "G", "T"]
    NNcount = np.zeros(16)
    NNend = np.zeros(4)
    for c, NN in enumerate(NNtable):
        NNcount[c] = NNlist.count(NN)
    for c, NN in enumerate(NNendtable):
        NNend[c] = seq[0].count(NN)
    # numbers below from Sugimoto et al. NAR (1996)
    NNEnthalpy = np.array(
        [
            -8.0,
            -9.4,
            -6.6,
            -5.6,
            -8.2,
            -10.9,
            -11.8,
            -6.6,
            -8.8,
            -10.5,
            -10.9,
            -9.4,
            -6.6,
            -8.8,
            -8.2,
            -8.0,
        ]
    )
    NNEntropy = np.array(
        [
            -21.9,
            -25.5,
            -16.4,
            -15.2,
            -21.0,
            -28.4,
            -29.0,
            -16.4,
            -23.5,
            -26.4,
            -28.4,
            -25.5,
            -18.4,
            -23.5,
            -21.0,
            -21.9,
        ]
    )
    NNendEnthalpy = np.array([0.6, 0.6, 0.6, 0.6])
    NNendEntropy = np.array([-9.0, -9.0, -9.0, -9.0])

    sumEnthalpy = np.sum(np.multiply(NNcount, NNEnthalpy)) + np.sum(
        np.multiply(NNend, NNendEnthalpy)
    )
    sumEntropy = np.sum(np.multiply(NNcount, NNEntropy)) + np.sum(
        np.multiply(NNend, NNendEntropy)
    )
    Tm = (sumEnthalpy * 1000) / (
        sumEntropy + (1.9872 * math.log(1e-7))
    ) - 273.15  # oligo concentration: 1e-7 M
    sumSalt = 0.075 + (3.795 * 0.01**0.5)  # monovalent: 0.075 M, bivalent: 0.01 M
    Tm += 16.6 * math.log10(sumSalt)  # salt correction
    Tm -= 0.72 * 20  # formamide correction
    return Tm


def runscreen(argin):
    """Screen Tm and write sequences that fulfill Tm requirement to file,
    to use as blast input"""
    dirname, header, seq, armlen, t1, t2, totallen, mode, index = argin
    fname = createoutput.blastinfilename(dirname, header, index)

    Tm = []
    siteChopped = []

    c = 0
    listSeqChopped = chopseq(seq, totallen, 1)

    # Filter sequences to remove long homopolymers
    noHomo_listSeq = []
    for target in listSeqChopped:
        if (
            "GGGGG" not in target
            and "AAAAA" not in target
            and "CCCCC" not in target
            and "TTTTT" not in target
        ):
            noHomo_listSeq.append(target)  # noHomo
        # Otherwise insert None to keep the index consistent
        else:
            noHomo_listSeq.append(None)

    for j, seqChopped in enumerate(noHomo_listSeq):
        if mode == "STARBARseq":
            # Each arm is its own DNA/RNA duplex, so both are screened
            # separately against their own floor. The recorded Tm is the
            # limiting arm, since that is what caps the probe pair.
            tm_padlock, tm_primer = snailarmtms(seqChopped)
            tm = min(tm_padlock, tm_primer)
            keep = (
                tm_padlock >= config.snail_screen_tm_padlock
                and tm_primer >= config.snail_screen_tm_primer
            )
        else:
            tm = calculatetm(seqChopped)
            keep = t1 < tm < t2  # Tm thresholding
        Tm.append(tm)
        if keep:
            c += 1
            siteChopped.append(j)

            # write files that can be used as input in blastn
            fasta_path = fname + "_" + str(c) + ".fasta"
            # The temp folder is created fresh for every run, so this file can
            # only already exist if two design sequences resolved to the same
            # prefix. Fail here rather than silently overwriting one block's
            # windows with another's: BLAST is then skipped for the survivor's
            # filenames and every block but one gets another block's
            # specificity verdicts. See
            # docs/design_sequence_filename_collision.md.
            if os.path.exists(fasta_path):
                raise FileExistsError(
                    f"{fasta_path} already exists: two design sequences share a "
                    f"BLAST filename prefix (design sequence {index}, header "
                    f"{header!r}). Their windows and BLAST results would be "
                    f"cross-assigned."
                )
            with open(fasta_path, "w") as fblast:
                fblast.write(">target_%d\n%s\n" % (c, seqChopped))
    return Tm, siteChopped


def thresholdtm(headers, sequences, dirname, designpars, mode=None):
    """Parallel process of Tm thresholding for input sequences

    Args:
        headers (list): list of headers
        sequences (list): list of sequences
        dirname (str): directory name
        designpars (list): list of design parameters
        mode (str): probe chemistry, one of readblast.MODES; defaults to
            config.mode. "BARseq" keeps the whole-window DNA/DNA Tm and the
            t1/t2 band; "STARBARseq" screens the padlock and primer arms
            separately as DNA/RNA duplexes against the config floors.

    Returns:
        Tm (list): list of Tm values. In STARBARseq mode this is the Tm of the
            limiting (lower) arm rather than of a whole-window duplex.
        siteChopped (list): list of indices of sequences that fulfill Tm requirement
    """
    if mode is None:
        mode = config.mode
    if mode not in readblast.MODES:
        raise ValueError(f"mode must be one of {readblast.MODES}, got {mode!r}")
    if mode == "STARBARseq":
        expected = config.snail_target_len
        if designpars[6] != expected:
            raise ValueError(
                f"STARBARseq needs a target length of {expected} nt "
                f"({config.snail_padlock_len} padlock + {config.snail_arm_gap} gap "
                f"+ {config.snail_primer_len} primer), got {designpars[6]}"
            )
        print(
            f"Screening arms separately: padlock Tm >= "
            f"{config.snail_screen_tm_padlock} C, primer Tm >= "
            f"{config.snail_screen_tm_primer} C "
            f"(t1/t2 = {designpars[3]}/{designpars[4]} are not used in this mode)"
        )

    # pack up inputs for multiprocessing
    inputs = []
    for c, i in enumerate(headers):
        inputs.append(
            (
                dirname,
                i,
                sequences[c],
                designpars[1],
                designpars[3],
                designpars[4],
                designpars[6],
                mode,
                c,  # disambiguates design sequences that share a header
            )
        )
    pool = multiprocessing.Pool(6)

    # unpack output from pool
    Tm = []
    siteChopped = []
    for argout in pool.map(runscreen, inputs):
        Tm.append(argout[0])
        siteChopped.append(argout[1])
    return Tm, siteChopped
