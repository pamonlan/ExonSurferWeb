#!/usr/bin/env python3
"""
Regenerate table.txt (transcript_id -> gene_symbol) for species whose
Zenodo-bundled table.txt was built with a gene_symbol/gene tag-priority bug
in prepare_species_db.py's build_table(): it stopped at whichever of
"gene_symbol:"/"gene:" appeared first in FASTA header order, and Ensembl
headers always list "gene:" (stable ID) before "gene_symbol:" (real symbol)
- so it always grabbed the stable ID instead of the symbol.

Uses the cDNA FASTA pyensembl already downloaded via `pyensembl install`
earlier in entrypoint.sh - no extra download needed.
"""
import gzip
import os
import sqlite3
import sys
import urllib.request

PYENSEMBL_CACHE = "/home/app/web/Data/pyensembl"
BLASTDB_DIR = "/home/app/web/Data/db"

# species_key -> (assembly, release) - must match species_config.py
SPECIES_PATHS = {
    "caenorhabditis_elegans": ("WBcel235", 108),
    "drosophila_melanogaster": ("BDGP6.32", 108),
    "saccharomyces_cerevisiae": ("R64-1-1", 108),
    "xenopus_tropicalis": ("UCB_Xtro_10.0", 108),
    "oryza_sativa": ("IRGSP-1.0", 57),
    "solanum_lycopersicum": ("SL3.0", 57),
    "glycine_max": ("Glycine_max_v2.1", 57),
    "zea_mays": ("Zm-B73-REFERENCE-NAM-5.0", 57),
}


def build_table_fixed(cdna_gz, table_out):
    with gzip.open(cdna_gz, "rt") as f_in, open(table_out, "w") as f_out:
        for line in f_in:
            if not line.startswith(">"):
                continue
            parts = line[1:].split()
            t_id = parts[0]
            gene_symbol = gene_id = None
            for p in parts:
                if p.startswith("gene_symbol:"):
                    gene_symbol = p.split(":", 1)[1]
                elif p.startswith("gene:"):
                    gene_id = p.split(":", 1)[1]
            symbol = gene_symbol or gene_id or t_id
            f_out.write(f"{t_id}\t{symbol}\n")


def ensure_gtf_name_columns(pdir):
    """
    Ensure every pyensembl .gtf.db table has gene_name and transcript_name
    columns (some Ensembl Plants releases like Zea mays omit them).

    Args:
        pdir (str): Path to the species pyensembl cache directory.
    """
    gtf_db = next(
        (os.path.join(pdir, f) for f in os.listdir(pdir) if f.endswith(".gtf.db")),
        None,
    )
    if gtf_db is None:
        return
    con = sqlite3.connect(gtf_db)
    changed = False
    for tbl in ("gene", "CDS", "transcript", "stop_codon", "exon", "start_codon"):
        cols = [r[1] for r in con.execute(f"PRAGMA table_info({tbl})").fetchall()]
        if not cols:
            continue
        if "gene_name" not in cols and "gene_id" in cols:
            con.execute(f"ALTER TABLE {tbl} ADD COLUMN gene_name TEXT")
            con.execute(f"UPDATE {tbl} SET gene_name = gene_id")
            changed = True
        if "transcript_name" not in cols and "transcript_id" in cols:
            con.execute(f"ALTER TABLE {tbl} ADD COLUMN transcript_name TEXT")
            con.execute(f"UPDATE {tbl} SET transcript_name = transcript_id")
            changed = True
    if changed:
        con.commit()
        print(f"[+] Patched missing gene_name/transcript_name columns in {gtf_db}")
    con.close()


def ensure_danio_chr25():
    """
    Download daniorerio_25.txt from Ensembl 108 if missing in Data/danio_rerio/.
    """
    danio_dir = "/home/app/web/Data/danio_rerio"
    chr25_path = os.path.join(danio_dir, "daniorerio_25.txt")
    if not os.path.isdir(danio_dir) or os.path.exists(chr25_path):
        return
    url = "https://ftp.ensembl.org/pub/release-108/fasta/danio_rerio/dna/Danio_rerio.GRCz11.dna.chromosome.25.fa.gz"
    try:
        with urllib.request.urlopen(url, timeout=120) as resp:
            with gzip.GzipFile(fileobj=resp) as gz, open(chr25_path, "w") as out:
                for line in gz:
                    s = line.decode("ascii").strip()
                    if s and not s.startswith(">"):
                        out.write(s)
        print(f"[+] Downloaded missing {chr25_path}")
    except Exception as exc:
        print(f"[!] Could not download daniorerio_25.txt: {exc}")


if __name__ == "__main__":
    ensure_danio_chr25()
    for species in sys.argv[1:]:
        if species not in SPECIES_PATHS:
            print(f"[!] {species}: unknown species, skipping")
            continue
        assembly, release = SPECIES_PATHS[species]
        pdir = os.path.join(PYENSEMBL_CACHE, assembly, f"ensembl{release}")
        if not os.path.isdir(pdir):
            print(f"[!] {species}: pyensembl cache dir not found ({pdir}), skipping")
            continue
        ensure_gtf_name_columns(pdir)
        cdna = next(
            (os.path.join(pdir, f) for f in os.listdir(pdir) if f.endswith("cdna.all.fa.gz")),
            None,
        )
        if cdna is None:
            print(f"[!] {species}: no cdna.all.fa.gz found in {pdir}, skipping")
            continue
        out_dir = os.path.join(BLASTDB_DIR, species)
        os.makedirs(out_dir, exist_ok=True)
        out = os.path.join(out_dir, "table.txt")
        build_table_fixed(cdna, out)
        print(f"[+] {species}: table.txt regenerated from {cdna}")
