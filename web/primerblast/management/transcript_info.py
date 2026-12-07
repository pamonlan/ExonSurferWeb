import ast
from functools import lru_cache
from ExonSurfer.ensembl import ensembl
from ExonSurfer.resources import resources
from ensembl.management.species_config import SPECIES_LIST, get_specie, get_release


@lru_cache(maxsize=16)
def _get_cached_genome_data(species):
    """Cache pyensembl Genome objects per species to avoid reloading pickles on every card."""
    sp = get_specie(species)
    return resources.get_genome_data(sp, get_release(sp))

# example test data
transcripts = {
    'Transcript 1': ['exon1', 'exon2', 'exon3', 'exon4'],
    'Transcript 2': ['exon2', 'exon3', 'exon5', 'exon6'],
    'Transcript 3': ['exon1', 'exon3', 'exon5']
}

exons = {
    'exon1': (10, 30),
    'exon2': (40, 60),
    'exon3': (80, 100),
    'exon4': (110, 130),
    'exon5': (140, 180),
    'exon6': (200, 210)
}
primers = {
    'F': (10, 30),
    'R': (120, 130)
}

lSpecies = SPECIES_LIST



def get_transcripts_exons_dict(gene):
    """
    This function takes a gene object and returns a dictionary of transcript
    objects, with transcript ID as keys, and exon objects as values.
    Args:
        gene [in] (gene object)   Gene object
        exclude_noncoding [in] (bool) False if all transcripts, True to exclude non
                          coding
        dTranscripts [out] (dict) Dictionary of transcript objects, with
                     transcript ID as keys, and exon objects as values
    """
    dT = {}
    dE = {}
    # get list of transcripts to iterate
    all_transcripts = ensembl.get_transcript_from_gene(gene)
    tcripts = ensembl.get_coding_transcript(all_transcripts)
    for tcript in tcripts:
        dT[tcript.id] = ensembl.get_exons_from_transcript(tcript)
        for exon in tcript.exons:
            dE[exon.id] = (exon.start, exon.end)
    return dT,dE

def get_exon_transcript_information(species = None, symbol=None,release=108, transcript = None):
    """
    Function that obtain the information of the transcripts and exons positions of a gene
    Args:
        species (string): Species name
        symbol (string): Gene symbol
        release (int): Ensembl release
    Returns:
        transcripts (dictionary): Dictionary with the exons of each transcript
        exons (dictionary): Dictionary with exons positions
    """
    data = ensembl.create_ensembl_data(release, 
                                       species)
    gene_obj = ensembl.get_gene_by_symbol(symbol, data)
    dT,dE = get_transcripts_exons_dict(gene_obj)
    # If transcript are provided, only return the information of that transcript
    if transcript != "ALL":
        dT = {transcript: dT[transcript]}
    return dT,dE, gene_obj.contig


def _parse_exon_id_list(val):
    """
    Parse a primer exon-position field (list or stringified list from TSV)
    into a clean list of Ensembl exon ID strings.

    Args:
        val: Raw value from primer_pair['for_pos'] or ['rev_pos'].

    Returns:
        list: List of exon ID strings.
    """
    if val is None or (isinstance(val, float) and val != val):
        return []
    parsed = val
    if isinstance(val, str):
        s = val.strip()
        if not s:
            return []
        try:
            parsed = ast.literal_eval(s)
        except Exception:
            return [x.strip() for x in s.split("_") if x.strip()]
    if not isinstance(parsed, (list, tuple, set)):
        return [str(parsed)]
    exon_ids = []
    for item in parsed:
        if isinstance(item, (list, tuple)) and item:
            exon_ids.append(str(item[0]))
        elif item:
            exon_ids.append(str(item))
    return exon_ids


def _format_exon_nums(nums):
    """
    Format a sorted list of 1-based exon numbers into a compact string.

    Args:
        nums (list): List of integer exon numbers.

    Returns:
        str: Formatted label (e.g., 'Exon 7', 'Exon 7–8 (junction)').
    """
    uniq = sorted(set(nums))
    if not uniq:
        return "—"
    if len(uniq) == 1:
        return f"Exon {uniq[0]}"
    if len(uniq) == 2 and uniq[1] == uniq[0] + 1:
        return f"Exon {uniq[0]}–{uniq[1]} (junction)"
    return "Exons " + ", ".join(str(n) for n in uniq)


def get_primer_exon_positions(species, primer_pair, detected_transcript_ids=None):
    """
    Compute 1-based exon positions per detected transcript for a primer pair.

    Args:
        species (str): Species key (e.g., 'homo_sapiens' or 'homo_sapiens_masked').
        primer_pair (dict): Primer pair dictionary with 'junction', optional
            'for_pos', 'rev_pos', and 'detected'.
        detected_transcript_ids (list|None): Optional list of transcript IDs.

    Returns:
        dict: Keys 'summary' (str), 'per_transcript' (list of dicts),
            and 'exon_labels' (dict mapping exon_id -> display label).
    """
    empty = {"summary": "", "per_transcript": [], "exon_labels": {}}
    if not primer_pair or not species:
        return empty

    junction_str = str(primer_pair.get("junction", "") or "")
    junction_exons = [e for e in junction_str.split("_") if e]
    for_exons = _parse_exon_id_list(primer_pair.get("for_pos"))
    rev_exons = _parse_exon_id_list(primer_pair.get("rev_pos"))

    if detected_transcript_ids is None:
        raw_det = str(primer_pair.get("detected", "") or "")
        detected_transcript_ids = [t.strip() for t in raw_det.split(";") if t.strip()]

    if not detected_transcript_ids:
        return empty

    try:
        data = _get_cached_genome_data(species)
    except Exception:
        return empty

    per_transcript = []
    exon_nums_seen = {eid: set() for eid in junction_exons}

    for tid in detected_transcript_ids:
        try:
            t_obj = data.transcript_by_id(tid)
        except Exception:
            continue
        exons = list(t_obj.exons)
        total_exons = len(exons)
        rank_map = {ex.id: idx + 1 for idx, ex in enumerate(exons)}

        j_nums = [rank_map[e] for e in junction_exons if e in rank_map]
        f_nums = [rank_map[e] for e in for_exons if e in rank_map]
        r_nums = [rank_map[e] for e in rev_exons if e in rank_map]

        for eid in junction_exons:
            if eid in rank_map:
                exon_nums_seen[eid].add(rank_map[eid])

        if not (j_nums or f_nums or r_nums):
            continue

        per_transcript.append({
            "transcript_id": tid,
            "transcript_name": getattr(t_obj, "name", tid) or tid,
            "total_exons": total_exons,
            "forward_label": _format_exon_nums(f_nums),
            "reverse_label": _format_exon_nums(r_nums),
            "junction_label": (
                f"Exon {min(j_nums)}–{max(j_nums)}" if len(set(j_nums)) > 1
                else (f"Exon {j_nums[0]}" if j_nums else "—")
            ),
        })

    if not per_transcript:
        return empty

    # Build concise one-line summary for results cards
    unique_pos = {
        (row["forward_label"], row["reverse_label"], row["total_exons"])
        for row in per_transcript
    }
    if len(unique_pos) == 1:
        row0 = per_transcript[0]
        if row0["forward_label"] != "—" or row0["reverse_label"] != "—":
            base = f"Fwd: {row0['forward_label']} | Rev: {row0['reverse_label']} (of {row0['total_exons']} exons)"
        else:
            base = f"{row0['junction_label']} (of {row0['total_exons']} exons)"
        if len(per_transcript) > 1:
            summary = f"{base} — identical across all {len(per_transcript)} detected transcripts"
        else:
            summary = f"{base} ({row0['transcript_name']})"
    else:
        parts = []
        for row in per_transcript[:3]:
            if row["forward_label"] != "—" or row["reverse_label"] != "—":
                parts.append(
                    f"{row['transcript_name']}: Fwd {row['forward_label']}, Rev {row['reverse_label']} (/{row['total_exons']})"
                )
            else:
                parts.append(f"{row['transcript_name']}: {row['junction_label']} (/{row['total_exons']})")
        if len(per_transcript) > 3:
            parts.append(f"+{len(per_transcript) - 3} more")
        summary = "; ".join(parts)

    # Build exon legend labels
    exon_labels = {}
    for eid in junction_exons:
        nums = sorted(exon_nums_seen.get(eid, set()))
        if len(nums) == 1:
            exon_labels[eid] = f"{eid} (Exon {nums[0]})"
        elif len(nums) > 1:
            exon_labels[eid] = f"{eid} (Exon {nums[0]}–{nums[-1]} across transcripts)"
        else:
            exon_labels[eid] = eid

    return {
        "summary": summary,
        "per_transcript": per_transcript,
        "exon_labels": exon_labels,
    }