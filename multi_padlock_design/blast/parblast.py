# for multi_padlock_design
# Xiaoyan, 2017


import os
import subprocess

from tqdm import tqdm

import multi_padlock_design.config as config
from multi_padlock_design.io import createoutput

Processes = []
Failed = []
NextProcess = 0
sites = 0
fname = str()
species = []
notMapped = []


def newblast():
    """Start a new blastn subprocess if there is work to do"""
    global Processes
    global NextProcess
    global fname

    if NextProcess < len(sites):
        blastf = fname + "_" + str(NextProcess + 1) + ".fasta"

        if not os.path.isfile(
            fname + "_" + str(NextProcess + 1) + "_blast.txt"
        ):  # skip already existing files
            txtcmd = " ".join(
                (
                    "blastn",
                    "-query",
                    '"' + blastf + '"',
                    "-db",
                    os.path.join(
                        '"' + config.BASE_DIR,
                        config.reference_transcriptome,
                        config.species + ".transcriptome" + '"',
                    ),
                    '-outfmt "10 std qseq sseq"',
                    "-out ",
                    '"' + fname + "_" + str(NextProcess + 1) + "_blast.txt" + '"',
                    "-word_size 7 -strand plus",
                )
            )

            blastnprocess = subprocess.Popen(txtcmd, shell=True)
            Processes.append(blastnprocess)
        NextProcess += 1


def runningblast():
    """Check any running processes and start new ones if there are spare slots"""
    global Processes
    global NextProcess

    for p in range(len(Processes) - 1, -1, -1):  # check the processes in reverse order
        if (
            Processes[p].poll() is not None
        ):  # if the process hasn't finished will return None
            if Processes[p].returncode != 0:
                Failed.append(Processes[p].returncode)
            del Processes[p]
    while (len(Processes) < config.max_MSA_processes) and (
        NextProcess < len(sites)
    ):  # more to do and some spare slots
        newblast()


def continueblast(listSiteChopped, headers, dirname, designpars):
    """Run blastn for the chopped sequences in parallel
    Args:
        listSiteChopped (list): list of chopped sequences
        headers (list): list of headers
        dirname (str): directory name
        designpars (list): list of design parameters

    """
    global Processes
    global NextProcess
    global sites
    global fname
    global species

    if designpars[0] == "mouse":
        species = 0
    elif designpars[0] == "human":
        species = 1

    Failed.clear()
    print("Starting blast..")
    for i, sites in tqdm(enumerate(listSiteChopped)):
        print(headers[i])
        NextProcess = 0
        # index must match the one screenseq/readblast use for this design
        # sequence, otherwise BLAST results are cross-assigned between blocks
        fname = createoutput.blastinfilename(dirname, headers[i], i)

        runningblast()  # start the max processes running
        while len(Processes) > 0:  # still going on
            runningblast()
        # without this a failed search reads as "no hits, not specific"
        if Failed:
            raise RuntimeError(
                f"{len(Failed)} blastn searches failed for {headers[i]} "
                f"(exit codes {sorted(set(Failed))})"
            )
    print("Blast finished!")
