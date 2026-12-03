"""Command-line entry point for cfh."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import click

from cfh.algorithms.cross_cohort_concordance import compare_cohort_runs
from cfh.benchmarks.positive_controls import evaluate_positive_controls
from cfh.benchmarks.positive_controls import summarize as summarize_controls
from cfh.cohort.outputs import DEFAULT_HONORABLE_MENTION_COUNT, write_cohort_scan_outputs
from cfh.cohort.recurrence import DEFAULT_MIN_DISTINCT_PATIENTS
from cfh.cohort.scan import (
    DEFAULT_N_PERMUTATIONS_MAX,
    DEFAULT_N_PERMUTATIONS_SMALL,
    run_cohort_scan,
)
from cfh.domain_function.handoff import PCAWG_RUN, SEQUENCE_RUN, TIERS, export_handoff
from cfh.gene_comparison import compare_gene_runs, write_comparison_tsv
from cfh.genes.registry import available_genes, load_gene_config
from cfh.real_benchmark import RealBenchmarkError, run_analysis, run_real_benchmark, write_outputs
from cfh.reporting.html_viewer import build_run_viewer

_HTML_OPTION = click.option(
    "--html/--no-html",
    default=True,
    show_default=True,
    help="Also assemble the backend-less static-site HTML viewer bundle (viewer/index.html) "
    "alongside this run's report.md/report.pdf.",
)


def _build_html_viewer_safely(run_directory: Path | None) -> Path | None:
    """Build the static HTML viewer for ``run_directory``, tolerating any
    failure the same way :func:`cfh.real_benchmark.write_outputs` tolerates
    a report.pdf failure: the viewer is a convenience rendering of data
    already fully captured in results.json/summary.json, so it must never
    take down an otherwise-successful run."""
    if run_directory is None:
        return None
    try:
        return build_run_viewer(run_directory)
    except Exception as exc:
        click.echo(
            f"Warning: HTML viewer could not be generated ({type(exc).__name__}: {exc})", err=True
        )
        return None


@click.group()
def main() -> None:
    """Cancer Fusion Hotspots command-line tools."""


@main.command("handoff-export")
@click.option("--out", required=True, type=click.Path(path_type=Path, file_okay=False))
@click.option(
    "--sequence-run",
    type=click.Path(path_type=Path, file_okay=False, exists=True),
    default=SEQUENCE_RUN,
    show_default=True,
    help="Sequence scorer run containing records, metrics, and the structure shortlist.",
)
@click.option(
    "--pcawg-run",
    type=click.Path(path_type=Path, file_okay=False),
    default=PCAWG_RUN,
    show_default=True,
    help="PCAWG sequence scorer run containing records and metrics (both required).",
)
@click.option(
    "--exclude-pcawg",
    is_flag=True,
    default=False,
    help="Leave the PCAWG DNA cases out on purpose (recorded as not_assessed).",
)
@click.option("--seed", type=click.IntRange(0, 4294967295), default=1, show_default=True)
@click.option("--jobs-per-day", type=click.IntRange(1, 100), default=30, show_default=True)
@click.option("--tier", "tiers", type=click.Choice(TIERS), multiple=True)
@click.option("--cohort", "cohorts", multiple=True)
@click.option(
    "--min-read-support",
    type=click.IntRange(min=0),
    help="Require this many split reads in one sample. Missing read counts are excluded.",
)
@click.option("--id", "ids", multiple=True, help="Explicit scorer record ID. Repeat for a list.")
def handoff_export(
    out: Path,
    sequence_run: Path,
    pcawg_run: Path,
    exclude_pcawg: bool,
    tiers: tuple[str, ...],
    cohorts: tuple[str, ...],
    min_read_support: int | None,
    ids: tuple[str, ...],
    jobs_per_day: int,
    seed: int,
) -> None:
    """Export scorer windows for independent AlphaFold monomer predictions.

    By default, export the shortlist and named cases. Selectors search all
    available records, intersecting different filters.
    """
    try:
        count = export_handoff(
            out,
            sequence_run,
            None if exclude_pcawg else pcawg_run,
            tiers=tiers,
            cohorts=cohorts,
            min_read_support=min_read_support,
            ids=ids,
            jobs_per_day=jobs_per_day,
            seed=seed,
        )
    except (OSError, ValueError) as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(f"Exported {count} chimeras and {2 * count} parent controls to {out}")


@main.command("list-genes")
def list_genes() -> None:
    """List gene symbols with a registered config."""
    for symbol in available_genes():
        click.echo(symbol)


@main.command("show-gene")
@click.argument("gene_symbol")
def show_gene(gene_symbol: str) -> None:
    """Print the resolved GeneConfig for a gene symbol."""
    config = load_gene_config(gene_symbol)
    click.echo(config.model_dump_json(indent=2))


@main.command("compare-genes")
@click.argument(
    "run_artifacts",
    nargs=-1,
    required=True,
    type=click.Path(path_type=Path, exists=True),
)
@click.option(
    "--output",
    "output_path",
    required=True,
    type=click.Path(path_type=Path, dir_okay=False),
    help="Path for the adjusted-p-value TSV report.",
)
def compare_genes(run_artifacts: tuple[Path, ...], output_path: Path) -> None:
    """BH-adjust p-values from existing run directories or results.json files."""
    try:
        rows = compare_gene_runs(list(run_artifacts))
        if not rows:
            raise click.ClickException("No applicable p-values were found in the run artifacts.")
        write_comparison_tsv(rows, output_path)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(f"Adjusted {len(rows)} p-values across {len(run_artifacts)} run artifacts")
    click.echo(f"report: {output_path}")


@main.command("compare-cohorts")
@click.argument(
    "run_artifacts", nargs=-1, required=True, type=click.Path(path_type=Path, exists=True)
)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path, dir_okay=False),
    help="Optional JSON report path; the report is always printed to stdout.",
)
@click.option(
    "--require-patient-disjoint",
    is_flag=True,
    help="Reject incomplete patient metadata or overlapping patients before comparing cohorts.",
)
def compare_cohorts(
    run_artifacts: tuple[Path, ...], output_path: Path | None, require_patient_disjoint: bool
) -> None:
    """CMH-test saved frame/domain tables for one gene across cohorts (offline)."""
    try:
        report = compare_cohort_runs(
            list(run_artifacts), require_patient_disjoint=require_patient_disjoint
        )
        rendered = json.dumps(report, indent=2, allow_nan=False) + "\n"
        if output_path is not None:
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(rendered)
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from None
    click.echo(rendered, nl=False)


@main.command("real-benchmark")
@click.argument("gene_symbol")
@click.argument("study_id")
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=Path("runs"),
    show_default=True,
)
@click.option("--n-permutations", type=click.IntRange(min=1), default=1_000, show_default=True)
@click.option("--output-stem", help="Override the output filename stem.")
@click.option(
    "--pdf/--no-pdf",
    default=True,
    show_default=True,
    help="Also render a self-contained report.pdf for human reviewers.",
)
@_HTML_OPTION
def real_benchmark(
    gene_symbol: str,
    study_id: str,
    output_dir: Path,
    n_permutations: int,
    output_stem: str | None,
    pdf: bool,
    html: bool,
) -> None:
    """Run the prototype live cBioPortal/Genome Nexus benchmark."""
    try:
        run = run_real_benchmark(gene_symbol, study_id, n_permutations=n_permutations)
        paths = write_outputs(
            run,
            output_dir,
            output_stem=output_stem,
            pdf=pdf,
            cli_args=[
                "real-benchmark",
                gene_symbol,
                study_id,
                "--output-dir",
                str(output_dir),
                "--n-permutations",
                str(n_permutations),
            ],
        )
    except RealBenchmarkError as exc:
        raise click.ClickException(str(exc)) from None
    except Exception as exc:
        raise click.ClickException(f"Benchmark failed: {type(exc).__name__}: {exc}") from None
    fisher_p_value = run.summary["fisher_p_value"]
    fisher_display = "unavailable" if fisher_p_value is None else f"{fisher_p_value:.6g}"
    if run.is_gene_pair:
        gene5, gene3 = run.summary["gene_pair"]
        click.echo(
            f"Analyzed {run.summary['eligible_event_count']} {run.gene_symbol} pair-eligible "
            f"fusions; observed {gene5}->{gene3}={run.summary['observed_count']}, "
            f"expected={run.summary['expected_count']:.2f}, Fisher p={fisher_display}"
        )
    else:
        click.echo(
            f"Analyzed {run.summary['total_fusions']} {run.gene_symbol} fusions; "
            f"mapped={run.summary['mapped_fusions']}, "
            f"in-frame={run.summary['in_frame_count']}, "
            f"domain-retained={run.summary['kinase_retained_count']}, "
            f"Fisher p={fisher_display}"
        )
    for warning in run.warnings:
        click.echo(f"Warning: {warning}", err=True)
    if html:
        viewer_path = _build_html_viewer_safely(paths.get("run_directory"))
        if viewer_path is not None:
            paths["viewer"] = viewer_path
    for kind, path in paths.items():
        click.echo(f"{kind}: {path}")


@main.command("analyze")
@click.argument("gene_symbol")
@click.argument("study_id")
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=Path("runs"),
    show_default=True,
)
@click.option("--n-permutations", type=click.IntRange(min=1), default=1_000, show_default=True)
@click.option(
    "--pdf/--no-pdf",
    default=True,
    show_default=True,
    help="Also render a self-contained report.pdf for human reviewers.",
)
@_HTML_OPTION
def analyze(
    gene_symbol: str, study_id: str, output_dir: Path, n_permutations: int, pdf: bool, html: bool
) -> None:
    """Run all registered algorithms for a configured gene and live study."""
    try:
        run = run_analysis(gene_symbol, study_id, n_permutations=n_permutations)
        paths = write_outputs(
            run,
            output_dir,
            pdf=pdf,
            cli_args=[
                "analyze",
                gene_symbol,
                study_id,
                "--output-dir",
                str(output_dir),
                "--n-permutations",
                str(n_permutations),
            ],
        )
    except RealBenchmarkError as exc:
        raise click.ClickException(str(exc)) from None
    except Exception as exc:
        raise click.ClickException(f"Analysis failed: {type(exc).__name__}: {exc}") from None
    if run.is_gene_pair:
        gene5, gene3 = run.summary["gene_pair"]
        click.echo(
            f"Analyzed {run.summary['eligible_event_count']} {run.gene_symbol} pair-eligible "
            f"fusion events; observed {gene5}->{gene3}={run.summary['observed_count']}, "
            f"expected={run.summary['expected_count']:.2f}"
        )
    else:
        click.echo(
            f"Analyzed {run.summary['total_fusions']} {run.gene_symbol} fusions with "
            f"{len(run.results)} registered algorithms"
        )
    for warning in run.warnings:
        click.echo(f"Warning: {warning}", err=True)
    if html:
        viewer_path = _build_html_viewer_safely(paths.get("run_directory"))
        if viewer_path is not None:
            paths["viewer"] = viewer_path
    for kind, path in paths.items():
        click.echo(f"{kind}: {path}")


@main.command("domain-screen")
@click.argument("archive", type=click.Path(exists=True, path_type=Path))
@click.option("--cohort", required=True, help="Cohort name recorded on the events.")
@click.option(
    "--genome-build",
    required=True,
    help="Assembly of the Genome Nexus and Ensembl annotation to use (e.g. GRCh37). Events "
    "are matched against it by their own NCBI_Build; there is no default.",
)
@click.option(
    "--mode",
    type=click.Choice(["any-domain", "key-domain"]),
    default="any-domain",
    show_default=True,
    help="any-domain evaluates every Pfam family the partners share; key-domain only each "
    "gene's key domain family.",
)
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=Path("runs/domain_screen"),
    show_default=True,
)
@click.option(
    "--cache-dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=None,
    help="Genome Nexus/Ensembl cache. Defaults to <output-dir>/.cohort_scan_cache.",
)
@click.option(
    "--genome-nexus-url",
    default=None,
    help="Genome Nexus base URL. Defaults to the public instance serving --genome-build.",
)
@click.option(
    "--input-format",
    type=click.Choice(["cbioportal-sv", "open-fusion-table"]),
    default="cbioportal-sv",
    show_default=True,
    help="cbioportal-sv: ARCHIVE is a study directory or tar. open-fusion-table: ARCHIVE is "
    "a TSV written by cfh.ingestion.open_fusion_tables.normalize_table.",
)
@click.option(
    "--genome-nexus-batch-size",
    type=click.IntRange(min=1),
    default=800,
    show_default=True,
    help="Gene symbols per canonical-transcript batch request. Lower it for tables with many "
    "symbols Genome Nexus does not resolve, whose batches are slow.",
)
@click.option(
    "--omit-unshared-rows",
    is_flag=True,
    default=False,
    help=(
        "Count no_shared_family rows, and rows with no transcript model for a partner,"
        " in the summary but leave them out of the TSV (rejected rows are kept)."
    ),
)
def domain_screen(
    archive: Path,
    cohort: str,
    genome_build: str,
    mode: str,
    output_dir: Path,
    cache_dir: Path | None,
    genome_nexus_url: str | None,
    input_format: str,
    genome_nexus_batch_size: int,
    omit_unshared_rows: bool,
) -> None:
    """Screen every fusion in ARCHIVE for domains rebuilt at the junction.

    ARCHIVE is a cBioPortal study directory or tar, or with
    --input-format open-fusion-table a normalized open fusion table TSV."""
    import requests

    from cfh.cohort.auto_config import PfamDescriptionSource
    from cfh.cohort.domain_screen import key_domain_family, screen_cohort, write_screen_outputs
    from cfh.ingestion.archive_reader import load_sv_dataframe
    from cfh.ingestion.open_fusion_sv_adapter import OPEN_PASSTHROUGH_COLUMNS, open_table_sv_rows
    from cfh.mapping.genome_nexus_source import GenomeNexusClient
    from cfh.mapping.transcript_models import TranscriptModelSource, genome_nexus_url_for_build

    cache = cache_dir or (output_dir / ".cohort_scan_cache")
    session = requests.Session()
    try:
        source = TranscriptModelSource(
            genome_build,
            genome_nexus_client=GenomeNexusClient(
                base_url=genome_nexus_url or genome_nexus_url_for_build(genome_build),
                session=session,
                max_retries=5,
                backoff_seconds=1.0,
            ),
            cache_dir=cache,
            session=session,
            prefetch_batch_size=genome_nexus_batch_size,
        )
    except ValueError as exc:
        raise click.ClickException(str(exc)) from None
    descriptions = PfamDescriptionSource(session=session, cache_dir=cache / "pfam_descriptions")
    open_table = input_format == "open-fusion-table"
    passthrough = OPEN_PASSTHROUGH_COLUMNS if open_table else ()
    try:
        raw_rows = open_table_sv_rows(archive) if open_table else load_sv_dataframe(archive)
        rows, summary = screen_cohort(
            raw_rows,
            source,
            cohort=cohort,
            mode=mode.replace("-", "_"),
            key_family=lambda gene: key_domain_family(gene, source.canonical(gene), descriptions),
            progress=lambda line: click.echo(line, err=True),
            passthrough_columns=passthrough,
            keep_unshared_rows=not omit_unshared_rows,
        )
        paths = write_screen_outputs(rows, summary, output_dir, extra_columns=passthrough)
    except Exception as exc:
        raise click.ClickException(f"Domain screen failed: {type(exc).__name__}: {exc}") from None
    unresolved = summary.get("unresolved_retired_symbols") or {}
    if unresolved:
        click.echo(
            f"WARNING: {len(unresolved)} retired HGNC symbols resolve under neither name "
            f"({summary.get('events_with_unresolved_retired_symbol')} events not assessed): "
            + ", ".join(f"{old}->{new}" for old, new in unresolved.items()),
            err=True,
        )
    click.echo(json.dumps(summary, indent=2, sort_keys=True))
    for kind, path in paths.items():
        click.echo(f"{kind}: {path}")


@main.command("cohort-scan")
@click.argument("study_id")
@click.option(
    "--output-dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=Path("runs"),
    show_default=True,
)
@click.option(
    "--min-patients",
    "min_distinct_patients",
    type=click.IntRange(min=0),
    default=DEFAULT_MIN_DISTINCT_PATIENTS,
    show_default=True,
    help="Recurrence gate: minimum distinct patients with an SV record in a gene.",
)
@click.option("--n-permutations", type=click.IntRange(min=1), default=1_000, show_default=True)
@click.option(
    "--adaptive/--no-adaptive",
    default=True,
    show_default=True,
    help="Start permutation tests at a small budget and escalate to "
    "--n-permutations unless the small-N result is clearly non-significant.",
)
@click.option(
    "--n-permutations-small",
    type=click.IntRange(min=1),
    default=DEFAULT_N_PERMUTATIONS_SMALL,
    show_default=True,
)
@click.option(
    "--n-permutations-max",
    type=click.IntRange(min=1),
    default=DEFAULT_N_PERMUTATIONS_MAX,
    show_default=True,
    help="Rerun a permutation test still at its floor 1/(n+1) with ten times the "
    "permutations, up to this budget, so the strongest signals can pass genome-wide FDR.",
)
@click.option(
    "--max-genes",
    type=click.IntRange(min=1),
    default=None,
    help="Cap the number of gated candidate genes actually analyzed (for a bounded run); "
    "reported before/after-gating counts are unaffected.",
)
@click.option(
    "--cache-dir",
    type=click.Path(path_type=Path, file_okay=False),
    default=None,
    help="Directory to cache batch Genome Nexus/Pfam-description lookups on disk. "
    "Defaults to <output-dir>/.cohort_scan_cache.",
)
@click.option(
    "--pdf/--no-pdf",
    default=True,
    show_default=True,
    help="Also render summary.pdf and full per-gene report.pdf files.",
)
@click.option(
    "--honorable-mention-count",
    type=click.IntRange(min=0),
    default=DEFAULT_HONORABLE_MENTION_COUNT,
    show_default=True,
    help="Size of the 'honorable mentions' highly ranked non-FDR-significant tier: the top N "
    "genes by raw Fisher p-value among genes that did NOT survive genome-wide FDR correction.",
)
@click.option(
    "--discover-cooccurrence",
    is_flag=True,
    help="Also test every analyzed fusion gene against every panel gene x alteration type "
    "(tumor-type-stratified, separate FDR family); writes cooccurrence_discovery.tsv/.json.",
)
@click.option(
    "--hypermutated-min-mutations",
    type=click.IntRange(min=1),
    default=None,
    help="With --discover-cooccurrence, exclude samples with at least this many panel mutations.",
)
@click.option(
    "--classify-junctions/--no-classify-junctions",
    default=True,
    show_default=True,
    help="Add the sequence-based domain-reconstitution class for fusions that cut a key "
    "domain (fetches coding sequence from Ensembl for those fusions).",
)
@click.option(
    "--progress/--quiet",
    default=True,
    show_default=True,
    help="Print one progress line per analyzed gene to stderr.",
)
@_HTML_OPTION
def cohort_scan(
    study_id: str,
    output_dir: Path,
    min_distinct_patients: int,
    n_permutations: int,
    adaptive: bool,
    n_permutations_small: int,
    n_permutations_max: int,
    max_genes: int | None,
    cache_dir: Path | None,
    pdf: bool,
    honorable_mention_count: int,
    discover_cooccurrence: bool,
    hypermutated_min_mutations: int | None,
    classify_junctions: bool,
    progress: bool,
    html: bool,
) -> None:
    """Genome-wide fusion-hotspot scan: gate cohort-wide SV recurrence, run
    the full algorithm suite for every gated gene (auto-configuring genes
    with no curated config), and FDR-correct across every scanned gene."""
    try:
        result = run_cohort_scan(
            study_id,
            min_distinct_patients=min_distinct_patients,
            n_permutations=n_permutations,
            adaptive=adaptive,
            n_permutations_small=n_permutations_small,
            n_permutations_max=n_permutations_max,
            max_genes=max_genes,
            cache_dir=cache_dir or (output_dir / ".cohort_scan_cache"),
            progress=(lambda line: click.echo(line, err=True)) if progress else None,
            discover_cooccurrence=discover_cooccurrence,
            hypermutated_min_mutations=hypermutated_min_mutations,
            classify_junctions=classify_junctions,
        )
        paths = write_cohort_scan_outputs(
            result, output_dir, pdf=pdf, honorable_mention_count=honorable_mention_count
        )
    except Exception as exc:
        raise click.ClickException(f"Cohort scan failed: {type(exc).__name__}: {exc}") from None

    ok_count = sum(1 for outcome in result.gene_outcomes if outcome.status == "ok")
    failed_count = len(result.gene_outcomes) - ok_count
    click.echo(
        f"{result.total_genes_before_gating} genes had SV records in {study_id}; "
        f"{result.genes_after_gating} passed the >= {min_distinct_patients}-patient gate "
        f"({result.curated_gene_count} curated, {result.auto_config_gene_count} auto-configured, "
        f"{result.non_coding_gene_count} non-coding, {result.unresolved_gene_count} unresolved)."
    )
    click.echo(f"Analyzed {ok_count} genes successfully, {failed_count} failed/skipped.")
    click.echo(f"FDR-significant genes (q<0.05): {len(result.significant_genes)}")
    for warning in result.warnings:
        click.echo(f"Warning: {warning}", err=True)
    if html:
        # ``cohort_scan``'s own "run_directory" is <run_id>/cohort_scan/ (its
        # summary.md/summary.pdf/gene_reports/ all live there); the viewer
        # bundle sits at the top-level <run_id>/viewer/, matching the exact
        # "open runs/<run_id>/viewer/index.html" path used for every run type.
        run_directory = paths.get("run_directory")
        viewer_path = _build_html_viewer_safely(
            run_directory.parent if run_directory is not None else None
        )
        if viewer_path is not None:
            paths["viewer"] = viewer_path
    for kind in (
        "run_directory",
        "summary_tsv",
        "summary_json",
        "fdr_family_tsv",
        "summary_markdown",
        "summary_pdf",
        "manuscript_markdown",
        "manuscript_pdf",
        "cooccurrence_discovery_tsv",
        "viewer",
    ):
        if kind in paths:
            click.echo(f"{kind}: {paths[kind]}")
    for gene_symbol, gene_paths in paths.get("gene_reports", {}).items():
        click.echo(f"gene_report[{gene_symbol}]: {gene_paths['run_directory']}")


@main.command("eval-controls")
@click.argument("run_directory", type=click.Path(path_type=Path, exists=True, file_okay=False))
@click.option("--alpha", type=click.FloatRange(0, 1), default=0.05, show_default=True)
@click.option(
    "--output",
    "output_path",
    type=click.Path(path_type=Path, dir_okay=False),
    default=None,
    help="TSV to write. Defaults to <scan directory>/positive_controls.tsv.",
)
def eval_controls(run_directory: Path, alpha: float, output_path: Path | None) -> None:
    """Score a finished cohort scan against textbook fusion biology."""
    try:
        checks = evaluate_positive_controls(run_directory, alpha=alpha)
    except FileNotFoundError as exc:
        raise click.ClickException(str(exc)) from None
    scan_directory = run_directory / "cohort_scan"
    output_path = (
        output_path
        or (scan_directory if scan_directory.is_dir() else run_directory) / "positive_controls.tsv"
    )
    with output_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(checks[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(checks)
    for check in checks:
        click.echo(
            f"{check['status'].upper():<14} {check['control']:<32} "
            f"{check['check']:<13} {check['detail']}"
        )
    counts = summarize_controls(checks)
    click.echo(
        f"{counts['pass']} passed, {counts['fail']} failed, "
        f"{counts['not_evaluable']} not evaluable; written to {output_path}"
    )


@main.command("report")
@click.argument(
    "run_directory",
    type=click.Path(path_type=Path, file_okay=False, exists=True),
)
@_HTML_OPTION
def report(run_directory: Path, html: bool) -> None:
    """Generate additional report artifacts for an already-written run
    directory (currently: the backend-less static-site HTML viewer bundle).

    Reads only artifacts a previous ``real-benchmark``/``analyze``/
    ``cohort-scan`` run already wrote to RUN_DIRECTORY (results.json /
    cohort_scan/summary.json / the existing SVG figures) -- no network
    access, no re-running any algorithm, nothing about the run's own
    numbers is touched."""
    if not html:
        click.echo("Nothing to do (--no-html).")
        return
    viewer_path = build_run_viewer(run_directory)
    if viewer_path is None:
        raise click.ClickException(
            f"{run_directory} has neither results.json nor cohort_scan/summary.json "
            "-- nothing to build a viewer from."
        )
    click.echo(f"viewer: {viewer_path}")


if __name__ == "__main__":
    main()
