# padlock design pipeline for multiplexed assay with multiple probes
# per target in cDNA-based expression profiling
# Xiaoyan, 2017
import sys
import traceback

import multi_padlock_design.config as config
from multi_padlock_design.barcodes import padlock_identifiers
from multi_padlock_design.blast import parblast, readblast
from multi_padlock_design.io import checkinput, createoutput, formatrefseq
from multi_padlock_design.select_probes import (
    distributeprobes,
    finalizeprobes,
    screenseq,
)

# Probe chemistry: 'STARBARseq' or 'BARseq'. Change it in config.py, which is
# also where the SNAIL arm geometry and Tm cutoffs live.
MODE = config.mode


def main() -> int:
    """Run the interactive probe design pipeline."""

    try:
        # get keyboard inputs and prepare sequences

        # design_pars : (species, int(armlen), int(interval), int(t1), int(t2),
        # number of probes per gene, total length)
        # outpars : (outdir, outdir_temp, input_type)
        # genepars : (genes, linkers, headers, variants)
        # designinput : (basepos, headers_wpos, sequences, variants_matching_sequence)

        # get keyboard inputs and prepare sequences
        designpars, outpars, genepars, designinput = checkinput.getdesigninput()
        # fmt = checkinput.checkformat(genepars[2])

        # Per-probe identifiers are assigned to the final probe subset, which only
        # exists when a per-gene probe count is given.
        if config.use_padlock_identifiers and not len(designpars[5]):
            raise ValueError(
                "use_padlock_identifiers is enabled but no per-gene probe count "
                "was given. Set 'Number of probes per gene' so identifiers can be "
                "assigned to the final probe subset."
            )

        # Tm screening
        Tm, siteChopped = screenseq.thresholdtm(
            designinput[1],
            designinput[2],
            outpars[1],
            designpars,  # armlen used, but not important, only total length
            MODE,
        )

        # Make blast database if it doesn't exist
        formatrefseq.blastdb(designpars[0])
        # Run blast in parallel
        parblast.continueblast(siteChopped, designinput[1], outpars[1], designpars)

        # Find specific targets
        siteCandidates, notMapped = readblast.getcandidates(
            siteChopped,
            designinput[1],
            outpars,
            designpars[1],
            designinput[3],
            config.specificity_by_tm,
            designpars[6],  # total length
            MODE,
        )  # used in readblastout
        print(f"Not mapped genes after candidate assignment: {notMapped}")
        # Per-gene funnel, so the log records where candidates were lost rather
        # than only how many survived each stage.
        for i, header in enumerate(designinput[1]):
            n_screened = len(siteChopped[i])
            n_specific = (
                int(siteCandidates[i].shape[1]) if len(siteCandidates) > i else 0
            )
            createoutput.logmessage(
                outpars,
                f"--- funnel: {header.split()[0].lstrip('>')} "
                f"windows passing Tm screen={n_screened}, "
                f"specific candidate regions={n_specific}, "
                f"unmappable sites={len(notMapped[i]) if len(notMapped) > i else 'NA'}",
            )
        createoutput.writetargetfile(
            designinput,
            siteCandidates,
            Tm,
            designpars[1],
            outpars,
            "3.AllSpecificTargets_",
            designpars[6],  # total length
        )

        # non-overlapping candidates
        targets, targetpos, mapTmlist = distributeprobes.asmanyprobes(
            siteCandidates, siteChopped, designinput[2], designpars
        )

        # correct positions
        targets, targetpos, notMapped, Tm = finalizeprobes.correctpos(
            designinput[0], targets, targetpos, notMapped, mapTmlist, Tm, siteChopped
        )

        # write genes with no candidates
        createoutput.emptyentries(targets, genepars[2], outpars)

        # fill up linker sequence and write
        probes = finalizeprobes.assembleprobes(targets, genepars, designpars[1])
        createoutput.writeprobefile(
            genepars[0],
            genepars[2],
            probes,
            Tm,
            targetpos,
            targets,
            outpars,
            designpars[1],
            "4.NonOverlappingProbes_",
        )

        # remove targets cannot be found in database
        finallist = finalizeprobes.removeunmapped(
            notMapped, targetpos, genepars[2], targets, Tm, probes
        )
        createoutput.writeprobefile(
            genepars[0],
            genepars[2],
            finallist[0],
            finallist[1],
            finallist[2],
            finallist[3],
            outpars,
            designpars[1],
            "5.ProbesDBMappable_",
        )

        # prioritize sequences without homopolymers and randomly select the fixed number
        #  of probes per gene (if applicable)
        if len(designpars[5]):
            sublist = finalizeprobes.selectprobes(
                int(designpars[5]), finallist, genepars[2], designpars[1], outpars
            )

            probes_out = sublist[0]
            identifiers = None
            if config.use_padlock_identifiers:
                codes = padlock_identifiers.load_identifiers(
                    config.padlock_identifier_file
                )
                robust = padlock_identifiers.validate_identifier_set(
                    codes, config.padlock_identifier_min_distance
                )
                identifiers = finalizeprobes.assign_identifiers(
                    sublist[3], codes, robust, headers=genepars[2]
                )
                # re-assemble selected probes with the per-probe identifier
                # inserted between the barcode and the downstream linker
                probes_out = finalizeprobes.assembleprobes(
                    sublist[3], genepars, designpars[1], identifiers=identifiers
                )

            createoutput.writeprobefile(
                genepars[0],
                genepars[2],
                probes_out,
                sublist[1],
                sublist[2],
                sublist[3],
                outpars,
                designpars[1],
                "6.ProbesRandomSubsetN=" + designpars[5] + "_",
                regions=sublist[4],
                identifiers=identifiers,
            )

        print("All finished!")
        return 0

    except Exception:
        print(sys.exc_info()[0])
        print(traceback.format_exc())
        return 1

    finally:
        if sys.stdin is not None and sys.stdin.isatty():
            print("Press Enter to continue ...")
            input()


if __name__ == "__main__":
    sys.exit(main())
