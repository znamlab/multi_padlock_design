# for multi_padlock_design
# Xiaoyan, 2017

import datetime
import os

import numpy as np


def usetime():
    """Use current time to create temporary folder"""
    t = str(datetime.datetime.now())[:19]
    t = t.replace("-", "")
    t = t.replace(":", "")
    t = t.replace(" ", "")
    return t


def tempdir(outdir):
    t = usetime()
    if outdir[:-1] == "/":
        outdir += "TempFolder" + t
    else:
        outdir += "/TempFolder" + t
    return outdir


def blastinfilename(dirname, filename, index=None):
    """Build the per-design-sequence path prefix for BLAST input/output files.

    Args:
        dirname (str): temp folder to write into.
        filename (str): the design sequence's fasta header.
        index (int): position of this design sequence in the design input.
            Pass it whenever there can be more than one design sequence. The
            prefix is otherwise derived purely from the header truncated to 30
            characters, and a gene whose variants only agree in patches is
            split into several consensus blocks that all carry the *same*
            header, so every block would share one set of
            <prefix>_target_<n>.fasta / _blast.txt files. See
            docs/design_sequence_filename_collision.md.

    Returns:
        str: path prefix; callers append "_<window number>" plus an extension.
    """
    toavoid = [":", "/", "\\", "[", "]", "?", '"', " ", "<", ">"]
    for i in toavoid:
        filename = filename.replace(i, "")

    # The marker goes after the header-derived part, so that the gene name
    # recovered in readblast.getcandidates (basename split on the first ".")
    # is unchanged.
    marker = "_target" if index is None else "_s%d_target" % index
    try:
        filenamefrag = filename.split("|")
        filename = os.path.join(
            dirname, filenamefrag[3] + filenamefrag[4] + marker
        )  # access number and name
    except Exception:
        filename = filename.replace("|", "")
        filename = os.path.join(
            dirname, filename[:30] + marker
        )  # first 30 characters
    return filename


# (designinput, siteCandidates, Tm, designpars[1], outpars, '3.AllSpecificTargets_')
def writetargetfile(designinput, sites, Tm, armlength, dirnames, fname, totallen):
    """Write file with target sequence, Tm and start position

    Args:
        designinput (list): list of design input
        sites (list): list of sites
        Tm (list): list of Tm
        armlength (int): arm length
        dirnames (list): list of directory names
        fname (str): file name
        totallen (int): total length of the probe
    """
    t = dirnames[1].split("TempFolder")[1]
    headers = designinput[1]
    sequences = designinput[2]
    with open(os.path.join(dirnames[0], fname + t + ".csv"), "w") as f:
        f.write("target,Tm,startpos\n")
        for i, header in enumerate(headers):
            f.write("%s\n" % header)
            try:
                for j in range(len(sites[i][0])):
                    for k in range(sites[i][0][j], sites[i][1][j] + 1):
                        f.write(
                            "%s,%f,%d\n"
                            % (sequences[i][k : k + totallen], Tm[i][k], k + 1)
                        )
            except Exception:
                pass
            f.write("\n")


def writeprobefile(
    acronym,
    headers,
    probes,
    Tm,
    targetpos,
    targets,
    dirnames,
    armlength,
    fname,
    regions=None,
    identifiers=None,
):
    """Write file with original header, target sequence, Tm and final probe sequence.

    When ``identifiers`` is provided (per-gene list of per-probe codes), an extra
    ``padlock_id`` column is appended.
    """
    t = dirnames[1].split("TempFolder")[1]
    header_cols = "acronym,target,Tm,startpos,endpos,padlock,transcript_region"
    if identifiers is not None:
        header_cols += ",padlock_id"
    with open(os.path.join(dirnames[0], fname + t + ".csv"), "w") as f:
        f.write(header_cols + "\n")
        for i, header in enumerate(headers):
            f.write("%s\n" % header)
            idxsort = np.argsort(targetpos[i])
            for j in idxsort:
                row = "%s,%s,%f,%d,%d,%s,%s" % (
                    acronym[i],
                    targets[i][j],
                    Tm[i][j],
                    targetpos[i][j] + 1,
                    # 1-based, inclusive. Taken from the target itself: the
                    # target is not always 2 * armlength long (SNAIL targets
                    # are padlock + gap + primer).
                    targetpos[i][j] + len(targets[i][j]),
                    probes[i][j],
                    regions[i][j] if regions else "",
                )
                if identifiers is not None:
                    row += ",%s" % identifiers[i][j]
                f.write(row + "\n")
            f.write("\n")


def logpath(dirnames):
    """Path of the run log file for this output directory.

    dirnames is the `outpars` tuple: (outdir, outdir_temp, input_type).
    """
    t = dirnames[1].split("TempFolder")[1]
    return os.path.join(dirnames[0], "log_" + t + ".txt")


def logmessage(dirnames, message):
    """Append a line to the run log and echo it to stdout.

    Drop reasons used to go to stdout only, which on a cluster run means they
    land in the scheduler output and are usually lost, leaving no record of why
    a probe disappeared between output files. Everything that removes a
    candidate should go through here.
    """
    print(message)
    with open(logpath(dirnames), "a") as f:
        f.write(str(message) + "\n")


def emptyentries(targets, headers, dirnames):
    """Write genes with no candidate at all to log file"""
    nocandidate = []
    for i in range(len(targets)):
        if not targets[i]:
            nocandidate.append(i)
    if len(nocandidate):
        with open(logpath(dirnames), "a") as f:
            f.write("%d Gene(s) have no probe candidates:\n" % len(nocandidate))
            for i in nocandidate:
                f.write("%s\n" % headers[i])
