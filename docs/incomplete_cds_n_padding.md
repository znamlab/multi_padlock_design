# N-padded CDS of incomplete transcripts could not be located, dropping whole genes

## Summary

`select_probes/finalizeprobes` classifies each probe as CDS / 5'UTR / 3'UTR by
locating a transcript's CDS inside its own cDNA with an exact substring search.
For a transcript whose annotation is 5'- or 3'-incomplete, Ensembl pads the CDS
with `N`, and the search can never succeed. The transcript then yields no
coordinates, every probe is labelled "unclassified region", and the region
filter drops all of them — the gene leaves the panel with no probes.

`Trbc2` lost all 4 of its probes this way in `genes_MOs_v12`. `Mast3` hit the
same problem in `genes_MOs_v10`, where it compounded a separate bug (see
`design_sequence_filename_collision.md`).

## What "incomplete" means

A transcript model is built from evidence, and GENCODE records where that
evidence stops. `Trbc2`'s only transcript carries:

```
tag "cds_start_NF"   tag "mRNA_start_NF"
```

`NF` is "not found": the model does not reach the 5' end of the mRNA, so the
annotated CDS does not contain the start codon. There are `cds_end_NF` /
`mRNA_end_NF` counterparts for the 3' end.

A CDS has to remain translatable, so its length must stay a multiple of three.
When a model begins part-way through a codon, Ensembl prepends 1 or 2 `N` to
restore the reading frame from the first complete codon. **The number of Ns is
the phase offset**, and those bases are not present in the transcript at all:

| transcript | gene | length | leading N | (length - N) mod 3 | first codon | last codon |
|---|---|---|---|---|---|---|
| ENSMUST00000103299.3 | Trbc2 | 522 | 1 | 2 | `NAG` | `TGA` |
| ENSMUST00000212140.2 | Mast3 | 1179 | 2 | 1 | `NNC` | `TGA` |
| ENSMUST00000166004.3 | Mast3 | 3966 | 0 | 0 | `ATG` | `TGA` |

Strip the padding and the first two are 521 and 1177 nt — neither a valid CDS
length. Add it back and both land exactly on a codon boundary. All three end in
a proper stop codon, so these are incomplete at the 5' end only.

### Trbc2 is not an evidence gap

`Trbc2` is a `TR_C_gene`, a T-cell receptor beta **constant** segment. TCR genes
are assembled by somatic V(D)J recombination and the start codon lives in the
**V segment**, which is only joined to C during lymphocyte development. The
germline C-segment model can therefore never contain a start codon;
`cds_start_NF` is permanent for this class, as it is for `IG_C_gene`
immunoglobulin constants. Any panel containing TCR or immunoglobulin constant
regions will hit this.

## Fix

`locate_cds(cdna_seq, cds_seq)` is now the single primitive for placing a CDS in
its cDNA, used by both `cds_coordinates` (the selection path) and `find_regions`
(via `find_start_end_sites`). It tries the plain substring search first, and only
if that fails strips the padding, locates the core, restores the offset and
clamps to the transcript:

```python
lead  = len(cds_seq) - len(cds_seq.lstrip("N"))
trail = len(cds_seq) - len(cds_seq.rstrip("N"))
return max(start - lead, 0), min(start + len(core) + trail, len(cdna_seq))
```

The clamp matters. A 5'-incomplete CDS conceptually begins *before* base 0, so
`start - lead` goes negative; clamping to 0 states that the transcript has no
5'UTR, which is the truth for a model that starts mid-CDS. Without it the gene
would acquire a phantom 5'UTR and probes there would be dropped by
`config.binding_regions`.

A CDS that is still not found after stripping — genuinely mismatched sequence,
or an all-N CDS — returns `None` as before, and `selectprobes` logs which
variant failed and that its candidates will be dropped.

Transcripts with a complete annotation take the original fast path and are
unaffected.

## Effect

```
ENSMUST00000103299.3 (Trbc2)  N=1  exact=False  ->  (0, 521)
ENSMUST00000212140.2 (Mast3)  N=2  exact=False  ->  (0, 1177)
ENSMUST00000166004.3 (Mast3)  N=0  exact=True   ->  (42, 4008)   unchanged
```

Trbc2 goes from 0 to 4 of 4 probes kept, classified as 2 CDS and 2 3'UTR, which
takes it back above `min_probes`.

`cds_coordinates` prints the transcripts it had to strip, so an incomplete
annotation stays visible rather than silently becoming a coordinate.

## Regression tests

`tests/test_region_classification.py`:

- an N-padded CDS is located rather than discarded;
- padding that would start before the transcript is clamped to 0 (Trbc2's real
  geometry);
- trailing padding is handled;
- a CDS genuinely absent from the cDNA is still omitted;
- an all-N CDS is omitted;
- a complete CDS is untouched, through both `locate_cds` and `find_regions`.

## Related

- A gene whose transcript has no locatable CDS still loses **every** probe,
  since they are all labelled unclassified and filtered out. Whether that is the
  right response to a missing annotation, as opposed to keeping the probes with
  no region label, is an open decision recorded in `TODO.md`.
