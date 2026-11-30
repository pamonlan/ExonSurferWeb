"""
Django management command to pre-compute ExonSurfer primer designs (default
parameters) for all curated HousekeepingGene entries in parallel.

Usage:
    python manage.py run_all_hk
    python manage.py run_all_hk --workers 4
    python manage.py run_all_hk --species homo_sapiens --limit 5
"""

import csv
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

from django.core.management.base import BaseCommand
from django.db import connections

from ensembl.management.species_config import get_specie
from ensembl.models import HousekeepingGene, Transcript
from primer_queue.models import PrimerJob
from primerblast.models import PrimerConfig, Result, Session


def _default_primer_config_unsaved():
    """
    Build an unsaved PrimerConfig instance matching the PrimerBlastForm defaults.

    Returns:
        PrimerConfig: Default configuration with primer_junction_design='spann_junction'.
    """
    return PrimerConfig(primer_junction_design="spann_junction")


def _resolve_transcript_target(species, gene_id):
    """
    Determine the exact Session.transcript string that PrimerBlastFormView
    produces for a gene when submitted with default settings.

    Args:
        species (str): Lowercase species key (e.g. 'homo_sapiens').
        gene_id (str): Ensembl / WormBase gene ID.

    Returns:
        str: 'ALL' if >1 protein-coding transcripts exist, or str([transcript_id]) if 1.
    """
    sp_display = get_specie(species)
    t_ids = list(
        Transcript.objects.filter(
            gene_id=gene_id,
            species=sp_display,
            transcript_biotype="protein_coding",
        ).values_list("transcript_id", flat=True)
    )
    if not t_ids:
        t_ids = list(
            Transcript.objects.filter(
                gene_id=gene_id,
                species=sp_display,
            ).values_list("transcript_id", flat=True)
        )
    if len(t_ids) > 1:
        return "ALL"
    if len(t_ids) == 1:
        return str([t_ids[0]])
    return "ALL"


def _run_single_hk(task):
    """
    Worker function: pre-compute default ExonSurfer primers for one housekeeping gene.

    Args:
        task (dict): Keys: species, rank, gene_id, gene_name, force.

    Returns:
        dict: QC summary row (species, rank, gene_id, gene_name, status, n_primers,
              elapsed_s, session_id, error).
    """
    connections.close_all()
    species = task["species"]
    rank = task["rank"]
    gene_id = task["gene_id"]
    gene_name = task["gene_name"]
    force = task["force"]
    t0 = time.monotonic()

    row = {
        "species": species,
        "rank": rank,
        "gene_id": gene_id,
        "gene_name": gene_name,
        "status": "error",
        "n_primers": 0,
        "elapsed_s": 0.0,
        "session_id": "",
        "error": "",
    }

    try:
        transcript_add = _resolve_transcript_target(species, gene_id)
        default_cfg = _default_primer_config_unsaved()

        # Step 1: Check whether an identical default Session is already cached
        if not force:
            existing = Session.objects.filter(
                symbol=gene_id,
                species=species,
                transcript=transcript_add,
                is_run=True,
            ).select_related("primer_config")
            for sess in existing:
                if sess.primer_config is not None and sess.primer_config == default_cfg:
                    res = Result.objects.filter(session_id=sess).first()
                    n_prim = len(res.get_primer_file()) if res is not None else 0
                    row.update({
                        "status": "cached",
                        "n_primers": n_prim,
                        "elapsed_s": round(time.monotonic() - t0, 2),
                        "session_id": str(sess.session_id),
                    })
                    return row

        # Step 2: Create default PrimerConfig + Session and execute ExonSurfer
        cfg = _default_primer_config_unsaved()
        cfg.save()
        session = Session.create_session(species, gene_id, transcript_add)
        session.set_design_config(cfg)
        session.save()

        session.run_session()
        session.refresh_from_db()

        if session.is_run:
            if not PrimerJob.objects.filter(session_id=session).exists():
                PrimerJob.objects.create(
                    session_id=session,
                    job_status="complete",
                    job_description="Pre-computed housekeeping gene",
                    job_result="complete",
                    job_error="",
                    job_queue="low",
                )
            res = Result.objects.filter(session_id=session).first()
            n_prim = len(res.get_primer_file()) if res is not None else 0
            row.update({
                "status": "ok" if n_prim > 0 else "no_primers",
                "n_primers": n_prim,
                "elapsed_s": round(time.monotonic() - t0, 2),
                "session_id": str(session.session_id),
            })
        else:
            # Clean up incomplete session so it does not pollute cache lookups
            session.delete()
            cfg.delete()
            row.update({
                "status": "no_primers",
                "elapsed_s": round(time.monotonic() - t0, 2),
            })

    except Exception as exc:
        row.update({
            "status": "error",
            "elapsed_s": round(time.monotonic() - t0, 2),
            "error": str(exc)[:300],
        })
    finally:
        connections.close_all()

    return row


class Command(BaseCommand):
    help = "Pre-compute default ExonSurfer primer designs for all HousekeepingGene rows."

    def add_arguments(self, parser):
        """
        Register CLI options for run_all_hk.

        Args:
            parser (argparse.ArgumentParser): Django command argument parser.
        """
        default_workers = max(1, (os.cpu_count() or 2) // 2)
        parser.add_argument(
            "--workers",
            type=int,
            default=default_workers,
            help=f"Parallel worker processes (default: half CPU cores = {default_workers}).",
        )
        parser.add_argument(
            "--species",
            type=str,
            default=None,
            help="Optional single species key to run (e.g. homo_sapiens).",
        )
        parser.add_argument(
            "--limit",
            type=int,
            default=None,
            help="Optional maximum number of genes to process (for testing).",
        )
        parser.add_argument(
            "--force",
            action="store_true",
            help="Re-run even if a matching completed default Session already exists.",
        )
        parser.add_argument(
            "--qc-csv",
            type=str,
            default="/home/app/web/Data/hk_precompute_qc.csv",
            help="Path to write per-gene QC summary CSV.",
        )

    def handle(self, *args, **options):
        """
        Execute the housekeeping pre-computation batch across worker processes.

        Args:
            options (dict): Parsed CLI options.
        """
        workers = max(1, int(options["workers"]))
        species_filter = options["species"]
        limit = options["limit"]
        force = bool(options["force"])
        qc_csv = options["qc_csv"]

        qs = HousekeepingGene.objects.all().order_by("species", "rank")
        if species_filter:
            qs = qs.filter(species=species_filter)
        if limit:
            qs = qs[:limit]

        tasks = [
            {
                "species": hk.species,
                "rank": hk.rank,
                "gene_id": hk.gene_id,
                "gene_name": hk.gene_name,
                "force": force,
            }
            for hk in qs
        ]
        total = len(tasks)
        self.stdout.write(
            f"[run_all_hk] Starting {total} housekeeping genes using {workers} workers "
            f"(CPU count={os.cpu_count()}, qc_csv={qc_csv})"
        )
        if total == 0:
            return

        # Close DB connections in parent before forking workers
        connections.close_all()

        fieldnames = [
            "species", "rank", "gene_id", "gene_name",
            "status", "n_primers", "elapsed_s", "session_id", "error",
        ]
        os.makedirs(os.path.dirname(qc_csv), exist_ok=True)
        counts = {"ok": 0, "cached": 0, "no_primers": 0, "error": 0}
        t_start = time.monotonic()

        with open(qc_csv, "w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            fh.flush()

            # Group by species and recycle worker pool per species so pyensembl
            # genome caches are freed between species (keeps RAM low).
            species_groups = {}
            for t in tasks:
                species_groups.setdefault(t["species"], []).append(t)

            done_idx = 0
            for sp_name, sp_tasks in species_groups.items():
                connections.close_all()
                with ProcessPoolExecutor(max_workers=workers) as pool:
                    futures = [pool.submit(_run_single_hk, t) for t in sp_tasks]
                    for fut in as_completed(futures):
                        done_idx += 1
                        res = fut.result()
                        counts[res["status"]] = counts.get(res["status"], 0) + 1
                        writer.writerow(res)
                        fh.flush()
                        self.stdout.write(
                            f"[{done_idx}/{total}] {res['species']} #{res['rank']:02d} "
                            f"{res['gene_name'] or res['gene_id']} ({res['gene_id']}) -> "
                            f"{res['status']} (primers={res['n_primers']}, {res['elapsed_s']}s)"
                            + (f" ERR: {res['error']}" if res["error"] else "")
                        )
                        self.stdout.flush()

        elapsed = round(time.monotonic() - t_start, 1)
        self.stdout.write(
            f"[run_all_hk] DONE in {elapsed}s | ok={counts['ok']} cached={counts['cached']} "
            f"no_primers={counts['no_primers']} error={counts['error']} | QC: {qc_csv}"
        )
