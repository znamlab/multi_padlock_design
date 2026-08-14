import re

from multi_padlock_design import config


def resolve_to_reference_symbols(names, reference_symbols, species=None):
    """Map gene symbols onto the spelling a reference actually uses.

    Symbols the reference already knows are left alone. Anything else is looked
    up in the Ensembl synonyms table (synonym -> gene ID) and mapped through the
    headers file (gene ID -> official gene_symbol), then finally tried
    case-insensitively. Because substitution only happens when a name is absent,
    the same call works for references that disagree with each other -- Ensembl
    115 calls it Marchf1 while Yao 2023 still says March1.

    The synonyms table is large, so it is only read if something fails to match
    directly.

    Args:
        names (iterable[str]): symbols to resolve, e.g. the panel's gene names.
        reference_symbols (iterable[str]): symbols the reference uses.
        species (str): defaults to config.species.

    Returns:
        tuple[dict[str, str], list[str]]: {original: symbol used by the
        reference} for everything that resolved, and the list that did not.
    """
    species = species or config.species
    reference_symbols = set(reference_symbols)

    resolved, pending = {}, []
    for name in dict.fromkeys(names):  # de-duplicate, keep order
        (resolved.__setitem__(name, name) if name in reference_symbols
         else pending.append(name))
    if not pending:
        return resolved, []

    # synonym -> Ensembl gene ID
    alias_to_id = {}
    try:
        with open(f"{config.BASE_DIR}/synonyms/{species}.synonyms.txt") as f:
            next(f, None)  # header row
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6 or not parts[0]:
                    continue
                for col in (parts[4], parts[5]):  # HGNC symbol, Gene Synonym
                    if col:
                        alias_to_id.setdefault(col.lower(), parts[0])
    except OSError as e:
        print(f"Could not read the synonyms table ({e}); falling back to case matching")

    # Ensembl gene ID -> official symbol, for the ids we actually need
    wanted = {alias_to_id[n.lower()] for n in pending if n.lower() in alias_to_id}
    id_to_symbol = {}
    if wanted:
        try:
            with open(
                f"{config.BASE_DIR}/{config.reference_transcriptome}/"
                f"{species}.allheaders.txt"
            ) as f:
                for line in f:
                    m = re.search(r"gene:(\S+?)(?:\.\d+)?\s", line)
                    s = re.search(r"gene_symbol:(\S+)", line)
                    if m and s and m.group(1) in wanted:
                        id_to_symbol.setdefault(m.group(1), s.group(1))
        except OSError as e:
            print(f"Could not read the headers file ({e})")

    by_lower = {s.lower(): s for s in reference_symbols}
    unresolved = []
    for name in pending:
        hit = id_to_symbol.get(alias_to_id.get(name.lower()))
        if hit not in reference_symbols:
            hit = by_lower.get(name.lower())
        if hit is None:
            unresolved.append(name)
        else:
            resolved[name] = hit
    return resolved, unresolved


def get_gene_synonyms(
    species: str,
    symbol: str,
):
    """Return the official gene symbol for a (species, gene) using Ensembl data.

    Looks up an Ensembl gene ID from a synonyms dictionary, then maps that to the
    official gene_symbol in the headers file. Returns None if not found.
    """
    ensembl_id = None

    ensembl_headers = config.BASE_DIR + f"/ensembl/{species}.allheaders.txt"
    ensembl_synonym_dict = config.BASE_DIR + f"/synonyms/{species}.synonyms.txt"

    # Look up synonym in dictionary
    with open(ensembl_synonym_dict) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 6:
                continue
            if symbol in parts:
                ensembl_id = parts[0]
                break

    if ensembl_id is None:
        print(f"Synonym {symbol} not found in synonym dict")
        return None

    print(f"Ensembl ID for {symbol} in {species}: {ensembl_id}")

    # Look up the official gene symbol in the headers
    with open(ensembl_headers) as f:
        for line in f:
            if f"gene:{ensembl_id}" in line:
                parts = line.strip().split(" ")
                for part in parts:
                    if part.startswith("gene_symbol:"):
                        return part.split(":")[1]

    return None
