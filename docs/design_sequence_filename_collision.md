# Consensus blocks shared BLAST filenames, so specificity verdicts were cross-assigned

## Summary

A gene whose transcript variants only agree in patches is split by
`io/retrieveseq.py` into several **consensus blocks**, each handed to the
pipeline as its own design sequence. Every block's fasta header is unique, but
only from character ~274 onwards (the blocks differ by a trailing
`, <start> to <end>`), and `io/createoutput.blastinfilename` derives the BLAST
filename prefix from the header **truncated to 30 characters**.

All blocks of a gene therefore shared one set of
`<prefix>_target_<n>.fasta` / `<prefix>_target_<n>_blast.txt` files. Each block
after the first was screened and reported using another block's BLAST results.

In `genes_MOs_v8` this affected **95 of 300 genes (32%)**.

## How it surfaced

`blast/check_specificity.py` was run as an independent audit of the finished
panel and rejected 23 of 1160 targets. Sixteen were the four renamed genes
(Fam19a1/Fam19a2/Ctgf/March1, a separate synonym issue). The other seven were
real off-target risks that the pipeline had passed as specific:

| gene | off-target hit | identity |
|---|---|---|
| Cadps2 | Cadps (paralog) | 93.5% over all 46 nt |
| Eif4a2 | Gm18949 (processed pseudogene) | 95.3% over 43 nt |
| Nfia | Nfic (paralog) | 84.4% over 45 nt |
| Atp2b2 | Atp2b3 (paralog) | 84.4% over 45 nt |
| Nav1 | Shox2, Sp9 | GC-rich `GCGGCGGCAGCGGC` repeat |
| Adcy8 | Mfsd12 | GC-rich repeat |
| Foxp2 | Actl10 | polyQ `(CAG)n` repeat |

These are not borderline Tm calls. They are hits the pipeline's own filter
would have rejected, had it been shown the right sequences.

## Mechanism

Three steps compound:

1. **`select_probes/screenseq.py`** writes each block's screened windows to
   `<prefix>_target_<n>.fasta`. With a shared prefix, later blocks overwrite
   earlier ones — and because `thresholdtm` runs blocks concurrently in a
   `multiprocessing.Pool`, which block wins is a race.
2. **`blast/parblast.py`** skips BLAST when the output file already exists (a
   resume feature). With a shared prefix it silently reuses another block's
   results instead of running the query.
3. **`blast/readblast.py`** reads `<prefix>_target_<n>_blast.txt` for window *n*
   of every block, so all blocks receive the verdicts computed for whichever
   block's files survived.

The result is not "unchecked" targets so much as **mis-checked** ones: a
different sequence was checked in their place, and the verdict was recorded
against a real per-window Tm, so nothing downstream looked wrong.

### Worked example: Cadps2

Three consensus blocks at transcript coordinates 284–362, 450–2147 and
2148–2472, i.e. 79, 1698 and 325 nt. Windows passing the screen: 34, 1142, 164
— total 1340.

Files actually on disk after the run: **1142**, exactly block 2's count. Blocks
1 and 3 had been overwritten, and their targets carried block 2's verdicts.

### Correlation

Every gene that failed `check_specificity` has a filename collision; every gene
without a collision passed.

| gene | design sequences | collision | audit |
|---|---|---|---|
| Cadps2, Nav1, Nfia, Atp2b2, Foxp2 | 3 | yes | **failed** |
| Eif4a2, Adcy8 | 2 | yes | **failed** |
| Slc17a7 | 2 | yes | passed |
| Gad1, Pvalb, Sst, Vip, Fat3, Mast3 | 1 | no | passed |

A collision does not guarantee a bad probe — some cross-assigned verdicts
happen to be correct — but it makes every verdict for that gene unreliable.

## What it was not

An earlier reading of the same symptom blamed `getcandidates` returning
candidate *ranges* `(start, end)` that `createoutput.writetargetfile` expands
position by position, apparently emitting windows that were never screened.
That was wrong. The apparent duplicate ranges (`1..21` twice in one file) are
just `writetargetfile` writing one section per design sequence, each restarting
`startpos` at 1 — with several identically-prefixed blocks per gene, the
sections look like repeated ranges. Recorded here because it is an easy trap to
fall into from the output files alone.

## Fix

`blastinfilename` takes an `index` — the design sequence's position in the
design input — and inserts an `_s<index>` marker:

```python
marker = "_target" if index is None else "_s%d_target" % index
```

The marker goes *after* the header-derived part so the gene-name recovery in
`getcandidates` (basename split on the first `.`) is unchanged. The index is
threaded from the three places that rebuild the prefix independently:
`screenseq.thresholdtm`/`runscreen`, `parblast.continueblast` and
`readblast.getcandidates`. They all iterate the design input in the same order,
so the same block always resolves to the same prefix.

`runscreen` additionally **refuses to overwrite an existing target fasta**. The
temp folder is created fresh per run, so an existing file can only mean a
collision. This is the check that would have made the bug loud in 2017 rather
than silent for eight years, and it guards against any future naming scheme
that collides.

After the fix, the Cadps2 case produces all 1340 fastas, with each block's
windows verified to be under its own filenames.

## Regression test

`tests/test_blast_filenames.py` pins:

- blocks sharing a header get distinct prefixes;
- the prefix is deterministic (three modules rebuild it independently);
- the gene-name recovery and the window-number parsing are unaffected by the
  marker;
- `index=None` keeps the legacy name;
- reusing an index raises `FileExistsError` instead of overwriting.

## Detecting recurrence

- The `runscreen` guard fails the run.
- Cheap manual check on any existing output directory — the number of headers
  in `1.InputSeq_*.fasta` should equal the number of distinct fasta prefixes in
  `TempFolder*/`:

  ```bash
  nh=$(grep -c "^>" "$g"/1.InputSeq_*.fasta)
  np=$(ls "$g"/TempFolder*/ | grep target | sed 's/_target_[0-9]*.*//' | sort -u | wc -l)
  [ "$nh" -eq "$np" ] || echo "$g: collision"
  ```

## Consequences

- `genes_MOs_v8` needs re-running: 95 of 300 genes have unreliable specificity
  verdicts. The other 205 are unaffected, but a whole-panel re-run is simpler
  than reconciling two provenances.
- Any earlier panel produced by this pipeline has the same flaw, in proportion
  to how many of its genes have multi-variant consensus blocks.
- Keep running `check_specificity.py` on finished panels. It is the only
  independent check on the design path, and it is what caught this.
