"""PIFBIF command-line interface.

Commands:
    gather     Resolve a query into complete protein records (sources + analysis + exports)
    show       Print a cached record summary (or full JSON)
    export     Re-export a cached record in chosen formats
    db-stage   Stage the UniRef30 database for fast local access (idempotent)
    msa-precompute  Precompute HHblits MSAs into the per-protein MSA cache
    worker-exec  Run one fleet item (adapter step / MSA search) on this machine
    fleet-check  Preflight: verify every configured fleet worker is ready
    plugins    Manage plugins: list (default), info <name>, new <name>, install <name>, uninstall <name> [--purge]
    pipelines  List pipeline definitions (pipelines/*.yaml)
    run        Run a pipeline or a single installed plugin on a record
    version    Show the PIFBIF version
"""

from __future__ import annotations

import json
import logging
import re
import sys
from pathlib import Path

import typer

from pifbif import __version__, benchmark, dbstage, msa_precompute
from pifbif import pipelines as pipelines_mod
from pifbif.adapter import AdapterError
from pifbif.config import Config
from pifbif.exports import export_all
from pifbif.models import ProteinRecord
from pifbif.pipeline import Pipeline
from pifbif.plugins.base import PluginContext
from pifbif.plugins.install import install_plugin, is_installed, uninstall_plugin

app = typer.Typer(
    name="pifbif",
    help="Protein Intelligence For Bioinformatics.",
    no_args_is_help=True,
)


def _load_config() -> Config:
    """Load the Config once per command (callers pass it to the helpers)."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    return Config.load()


def _pipeline(config: Config) -> Pipeline:
    return Pipeline(config)


def _record_dir(config: Config, record_id: str) -> Path:
    return config.cache_dir / "records" / record_id


def _load_record(config: Config, record_id: str) -> ProteinRecord:
    path = _record_dir(config, record_id) / "record.json"
    if not path.exists():
        raise typer.Exit(f"no cached record {record_id!r} (run `pifbif gather` first)")
    return ProteinRecord.from_json(path.read_text())


def _load_batch(config: Config, batch_id: str) -> dict | None:
    """Load a gather batch manifest (cache/records/batches/<batch_id>.json)."""
    path = config.cache_dir / "records" / "batches" / f"{batch_id}.json"
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except (json.JSONDecodeError, OSError):
        return None


def _parse_formats(spec: str) -> tuple[str, ...]:
    return tuple(f.strip() for f in spec.split(",") if f.strip())


@app.command()
def gather(
    query: str = typer.Argument(
        ...,
        help="UniProt accession, NCBI RefSeq protein accession (NP_/XP_/WP_/...), "
        "gene name, or FASTA file path",
    ),
    organism: str = typer.Option(None, help="NCBI taxon id or scientific name (for gene queries)"),
    limit: int = typer.Option(3, help="Max records to build (0 = all candidates)"),
    plugins: list[str] = typer.Option(None, "--plugins", help="Only run these plugins"),
    exclude: list[str] = typer.Option(None, "--exclude", help="Skip these plugins (e.g. uniprot)"),
    formats: str = typer.Option("json,md,fasta,csv", help="Comma-separated export formats"),
) -> None:
    """Resolve a query into complete protein knowledge records."""
    config = _load_config()
    pipe = _pipeline(config)
    records, batch_id = pipe.gather(
        query,
        organism=organism,
        limit=limit,
        plugins=plugins,
        exclude=exclude,
        formats=_parse_formats(formats),
    )
    for rec in records:
        typer.echo(f"\n=== {rec.record_id} ===")
        typer.echo(f"  protein: {rec.protein_name or '?'}  gene: {rec.gene.primary or '?'}")
        typer.echo(f"  organism: {rec.organism.scientific_name or '?'}")
        typer.echo(f"  sequence: {rec.sequence.length} aa (tier {rec.sequence.source_tier})")
        typer.echo(f"  domains: {len(rec.domains)}  interactions: {len(rec.interactions)}  "
                   f"pathways: {len(rec.pathways)}  references: {len(rec.references)}")
        typer.echo(f"  completeness: {rec.analysis.completeness}")
        for p in rec.provenance:
            mark = {"ok": "+", "skipped": "-", "error": "!"}[p.status]
            detail = f" ({p.error})" if p.error else ""
            typer.echo(f"   [{mark}] {p.source}{detail}")
    typer.echo(f"\n{len(records)} record(s) written to exports/")
    if batch_id:
        typer.echo(f"batch {batch_id} ({len(records)} records) — "
                   f"run batch pipelines with: pifbif run <pipeline> {batch_id}")


@app.command("benchmark-gather")
def benchmark_gather(
    n_bm5: int = typer.Option(25, help="Number of BM5 complexes to select (0 = none)"),
    n_effector_pairs: int = typer.Option(20, help="Number of effector pairs to select"),
    eff_all: bool = typer.Option(
        False, "--eff-all",
        help="Select ALL same-organism effector pairs (no per-organism or total caps)"),
    min_len: int = typer.Option(50, help="Min effector length (aa)"),
    max_len: int = typer.Option(400, help="Max effector length (aa)"),
    validation: bool = typer.Option(
        False, "--validation",
        help="Build the effector-host validation batch (known complexes) instead"),
) -> None:
    """Download BM5 + DFVF datasets, select entries, write a benchmark batch."""
    from pifbif import benchmark
    config = _load_config()
    pipe = _pipeline(config)
    if validation:
        batch_id = benchmark.build_validation_manifest(pipe.config)
        m = json.loads(
            (pipe.config.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text()
        )
        typer.echo(f"validation batch {batch_id} written "
                   f"({m['n_validation']} known effector-host complexes)")
        typer.echo(f"run with: pifbif run pipeline_benchmark {batch_id}")
        return
    if eff_all:
        n_eff, per_org = None, None
    else:
        n_eff, per_org = n_effector_pairs, 2
    batch_id = benchmark.build_manifest(
        pipe.config, n_bm5=n_bm5, n_effector_pairs=n_eff,
        min_len=min_len, max_len=max_len, per_org_cap=per_org,
    )
    m = json.loads(
        (pipe.config.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text()
    )
    typer.echo(f"benchmark batch {batch_id} written "
               f"({m['n_bm5']} BM5 + {m['n_effector_pairs']} effector pairs)")
    typer.echo(f"run with: pifbif run pipeline_benchmark {batch_id}")


@app.command("effector-gather")
def effector_gather(
    input_dir: str = typer.Argument(
        ..., help="Folder containing effectors.fasta + genome.fasta"),
) -> None:
    """Build an Effector_scanner1 batch from a folder of two FASTA files."""
    from pifbif import effector_scan
    config = _load_config()
    pipe = _pipeline(config)
    try:
        batch_id, n_eff, n_gen = effector_scan.build_manifest(pipe.config, input_dir)
    except (FileNotFoundError, ValueError) as exc:
        raise typer.Exit(str(exc)) from exc
    typer.echo(f"effector-scanner batch {batch_id} written "
               f"({n_eff} effectors x {n_gen} genome proteins)")
    typer.echo(f"run with: pifbif run Effector_scanner1 {batch_id}")


@app.command()
def show(
    record_id: str = typer.Argument(..., help="Record id (e.g. P00533)"),
    full: bool = typer.Option(False, "--full", help="Print the full JSON record"),
) -> None:
    """Show a cached record."""
    config = _load_config()
    rec = _load_record(config, record_id)
    if full:
        typer.echo(rec.to_json())
        return
    typer.echo(f"Record: {rec.record_id}")
    typer.echo(f"  protein: {rec.protein_name or '?'}  gene: {rec.gene.primary or '?'}")
    typer.echo(f"  organism: {rec.organism.scientific_name or '?'} (taxon {rec.organism.taxon_id or '?'})")
    typer.echo(f"  sequence: {rec.sequence.length} aa, md5 {rec.sequence.md5}, tier {rec.sequence.source_tier}")
    if rec.dna.seq:
        typer.echo(f"  cds: {rec.dna.length} bp, GC {rec.dna.gc}")
    typer.echo(f"  localization: {rec.localization.effective or '?'}  (flag loc={rec.flags.get('loc')})")
    typer.echo(f"  domains: {len(rec.domains)}  ptms: {len(rec.ptms)}  variants: {len(rec.variants)}")
    typer.echo(f"  interactions: {len(rec.interactions)}  pathways: {len(rec.pathways)}  references: {len(rec.references)}")
    if rec.enzyme.ec:
        typer.echo(f"  ec: {rec.enzyme.ec}")
    typer.echo(f"  completeness: {rec.analysis.completeness}")
    typer.echo("  provenance:")
    for p in rec.provenance:
        typer.echo(f"    {p.status:8s} {p.source}  {p.error or ''}")


@app.command()
def export(
    record_id: str = typer.Argument(..., help="Record id (e.g. P00533)"),
    formats: str = typer.Option("json,md,fasta,csv", help="Comma-separated export formats"),
) -> None:
    """Re-export a cached record to exports/."""
    config = _load_config()
    rec = _load_record(config, record_id)
    out_dir = config.exports_dir / rec.record_id
    paths = export_all(rec, _parse_formats(formats), out_dir)
    for p in paths:
        typer.echo(str(p))


@app.command("db-stage")
def db_stage(
    dest: str = typer.Option(
        str(dbstage.DEFAULT_DEST), "--dest",
        help="Destination directory for the staged database(s) "
             "(default /dev/shm/uniref30)"),
    source: str = typer.Option(
        str(dbstage.DEFAULT_SOURCE), "--source",
        help="Directory containing the database ffdata/ffindex files"),
    dbs: list[str] = typer.Option(
        None, "--db",
        help="Database basename to stage (repeatable). Default: "
             f"{dbstage.DB_BASENAME}"),
) -> None:
    """Stage HHblits database(s) for fast local access (idempotent).

    Copies the ffdata/ffindex files HHblits needs (a3m + hhm + cs219) for
    each database basename into --dest and writes a per-database
    .db_stage.<basename>.json completion marker. Re-running is a no-op when
    the staged files are intact. Use the printed prefixes as the ``msa_dbs``
    plugin setting (or PIFBIF_UNIREF30 for the single-DB case).
    """
    dest_p = Path(dest)
    basenames = dbs or [dbstage.DB_BASENAME]
    for b in basenames:
        if dbstage.is_staged(dest_p, b):
            typer.echo(f"already staged: {b}")
        else:
            def progress(name: str, size: int, _b=b) -> None:
                typer.echo(f"  [{_b}] copying {name} ({size / 1e9:.1f} GB)")
            info = dbstage.stage_db(Path(source), dest_p, b, progress=progress)
            typer.echo(f"staged {len(info['files'])} files for {b} into {dest_p}")
    for b in basenames:
        typer.echo(f"PIFBIF_UNIREF30={dbstage.uniref30_prefix(dest_p, b)}")


def _parse_fasta(path: Path) -> dict[str, str]:
    """Parse a FASTA file into {header: sequence}."""
    sequences: dict[str, str] = {}
    label: str | None = None
    chunks: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if label is not None:
                sequences[label] = "".join(chunks)
            head = line[1:].strip()
            label = head.split()[0] if head else "seq"
            chunks = []
        elif line.strip():
            chunks.append(line.strip())
    if label is not None:
        sequences[label] = "".join(chunks)
    return sequences


@app.command("msa-precompute")
def msa_precompute_cmd(
    batch: str = typer.Option(
        None, "--batch",
        help="Batch id (sequences taken from its cached records)"),
    fasta: Path = typer.Option(
        None, "--fasta",
        help="FASTA file with the sequences to precompute"),
    dbs: list[str] = typer.Option(
        None, "--db",
        help="HHblits database prefix (repeatable; all are searched in one "
             "run). Overrides --uniref30 when given."),
    uniref30: str = typer.Option(
        None, "--uniref30",
        help="UniRef30 database prefix (default: $PIFBIF_UNIREF30 or the "
             "shared-Lustre database); used when --db is not given"),
    n_cpu: int = typer.Option(8, "--n-cpu", help="cores per HHblits search"),
    parallel: int = typer.Option(4, "--parallel",
                                 help="parallel HHblits searches"),
    max_cores: int = typer.Option(16, "--max-cores",
                                  help="cap on parallel × n_cpu (serial pass)"),
    timeout: float = typer.Option(3600.0, "--timeout",
                                  help="seconds per HHblits search (0 = none)"),
) -> None:
    """Precompute HHblits MSAs into the per-protein MSA cache (1.5).

    Fills cache/msa/ for every sequence in --batch (or --fasta) so that
    BOLTZ2 and PPLM-Contact start from a warm cache: every BOLTZ2 model is
    built from a real MSA and the contact stage skips HHblits. Use a staged
    UniRef30 (see `pifbif db-stage`) for fast searches.
    """
    if batch is None and fasta is None:
        raise typer.Exit("pass --batch <batch_id> or --fasta <file>")
    config = _load_config()
    sequences: dict[str, str] = {}
    if batch is not None:
        manifest = _load_batch(config, batch)
        if manifest is None:
            raise typer.Exit(f"no batch manifest for batch_id {batch!r}")
        for rid in manifest["record_ids"]:
            rec = _load_record(config, rid)
            bm = rec.flags.get("benchmark")
            if bm and bm.get("track") == "bm5":
                for side in ("receptor", "ligand"):
                    s = benchmark.extract_seq_from_pdb(Path(bm[side]))
                    if s:
                        sequences[f"{rid}:{side}"] = s
            elif bm and bm.get("track") == "effector":
                for side in ("a", "b"):
                    s = (bm.get(side) or {}).get("sequence")
                    if s:
                        sequences[f"{rid}:{side}"] = s
            elif rec.sequence and rec.sequence.seq:
                sequences[rid] = rec.sequence.seq
    else:
        assert fasta is not None
        sequences = _parse_fasta(fasta)
    if not sequences:
        raise typer.Exit("no sequences found")
    db_prefixes = msa_precompute.msa_db_prefixes(
        {"msa_dbs": dbs or [], "uniref30": uniref30})
    results = msa_precompute.precompute(
        config.cache_dir, sequences, db_prefixes,
        msa_precompute.default_hhblits(),
        n_cpu=n_cpu, parallel=parallel, max_cores=max_cores, timeout=timeout)
    n_new = sum(1 for v in results.values() if v == "new")
    n_cached = sum(1 for v in results.values() if v == "cached")
    n_err = sum(1 for v in results.values() if v.startswith("error"))
    typer.echo(f"precomputed: {n_new} new, {n_cached} already cached, "
               f"{n_err} errors "
               f"({len(set(sequences.values()))} unique sequences)")
    for label, status in sorted(results.items()):
        if status.startswith("error"):
            typer.echo(f"  {label}: {status}")


@app.command("worker-exec")
def worker_exec(
    payload: Path = typer.Argument(
        None, help="Item payload JSON file (written by the control node)"),
    check: bool = typer.Option(
        False, "--check",
        help="Run the local preflight checks and print them as JSON"),
) -> None:
    """Run one fleet item (an adapter step or an MSA search) on THIS machine.

    Invoked by the control node — locally or over SSH. It reads the item
    payload and executes it, writing ``io.json`` to the item's workdir. With
    ``--check`` it prints the local capability report as JSON (this is what
    ``pifbif fleet-check`` runs on remote workers).
    """
    from pifbif import fleet
    cfg = _load_config()
    if check:
        fcfg = fleet.FleetConfig.from_user_settings(cfg.user_settings)
        typer.echo(json.dumps(fleet._local_checks(fcfg, cfg)))
        return
    if payload is None:
        raise typer.Exit("pass an item payload JSON file (or --check)")
    item = fleet.Item.from_dict(json.loads(payload.read_text()))
    io = fleet.execute_item(item, cfg)
    detail = f" ({io.get('error')})" if io.get("error") else ""
    typer.echo(f"{item.item_id}: {io.get('status')}{detail}")
    if io.get("status") != "ok":
        raise typer.Exit(1)


@app.command("fleet-check")
def fleet_check_cmd() -> None:
    """Preflight: verify every configured fleet worker is ready.

    Checks each worker (local in-process, remote over SSH): reachability,
    required conda envs present, UniRef30 ``db_cache`` staged, cores/GPUs, and
    current load. Prints a per-worker report and exits non-zero if any worker
    is not ready — run this before a distributed run.
    """
    from pifbif import fleet
    cfg = _load_config()
    fcfg = fleet.FleetConfig.from_user_settings(cfg.user_settings)
    if not fcfg.enabled:
        raise typer.Exit("no fleet workers configured (add a `fleet:` section to .pifbif.yaml)")
    report = fleet.fleet_check(fcfg, cfg)
    all_ok = True
    for e in report:
        status = "ok" if e["ok"] else "NOT READY"
        typer.echo(f"{e['name']:<16} {status}")
        checks = e.get("checks", {})
        if isinstance(checks, dict):
            if "error" in checks:
                typer.echo(f"    error: {checks['error']}")
            envs = checks.get("envs")
            if isinstance(envs, dict):
                missing = [k for k, v in envs.items() if not v]
                if missing:
                    typer.echo(f"    missing envs: {', '.join(missing)}")
            db = checks.get("db_cache")
            if isinstance(db, dict):
                for name, present in db.items():
                    typer.echo(f"    db_cache[{name}]: {'staged' if present else 'MISSING'}")
            if checks.get("load"):
                typer.echo(f"    load: {' '.join(map(str, checks['load']))}")
        if not e["ok"]:
            all_ok = False
    if not all_ok:
        raise typer.Exit(1)


plugins_app = typer.Typer(
    help="Manage plugins (list, info, install, uninstall).",
    invoke_without_command=True,  # bare `pifbif plugins` lists (callback fallback)
)
app.add_typer(plugins_app, name="plugins")


def _plugins_table(config: Config) -> None:
    pipe = _pipeline(config)
    typer.echo(
        f"{'name':<16} {'kind':<10} {'default':<8} {'external':<10} "
        f"{'installed':<10} description"
    )
    for p in pipe.registry.list():
        m = p.manifest()
        typer.echo(
            f"{p.name:<16} {p.kind.value:<10} {str(p.default):<8} "
            f"{('yes' if p.is_external else 'no'):<10} "
            f"{('yes' if is_installed(p, pipe.config) else 'no'):<10} {m.description or ''}"
        )


@plugins_app.callback()
def _plugins_callback(ctx: typer.Context) -> None:
    """Manage plugins. With no subcommand, lists all plugins."""
    if ctx.invoked_subcommand is None:
        _plugins_table(_load_config())


@plugins_app.command("list")
def plugins_list() -> None:
    """List discovered plugins with install status."""
    _plugins_table(_load_config())


@plugins_app.command("info")
def plugins_info(name: str = typer.Argument(..., help="Plugin name")) -> None:
    """Show details for one plugin."""
    config = _load_config()
    pipe = _pipeline(config)
    p = pipe.registry.get(name)
    if p is None:
        raise typer.Exit(f"unknown plugin {name!r}")
    m = p.manifest()
    typer.echo(f"name: {p.name}")
    typer.echo(f"version: {p.version}")
    typer.echo(f"kind: {p.kind.value}")
    typer.echo(f"default: {p.default}")
    typer.echo(f"external: {'yes' if p.is_external else 'no'}")
    typer.echo(f"installed: {'yes' if is_installed(p, pipe.config) else 'no'}")
    if p.is_external:
        typer.echo(f"conda_env: {p.conda_env}")
        typer.echo(f"command: {p.command}")
        typer.echo(f"requires_gpu: {p.requires_gpu}")
        typer.echo(f"min_storage_gb: {p.min_storage_gb}")
        inst = m.install
        if inst:
            typer.echo(
                f"install: type={inst.type} url={inst.url or '-'} "
                f"packages={inst.packages or '-'} channels={inst.channels or '-'} "
                f"pip={inst.pip or '-'} env_file={inst.env_file or '-'} "
                f"binary={inst.binary or '-'} "
                f"entry={inst.entry or '-'} python={inst.python or '-'} "
                f"size_gb={inst.size_gb}"
            )
            if inst.notes:
                typer.echo(f"notes: {inst.notes}")
    typer.echo(f"description: {m.description or '-'}")


@plugins_app.command("new")
def plugins_new(name: str = typer.Argument(..., help="Plugin name (lowercase)")) -> None:
    """Scaffold a new plugin from the template (pifbif/plugins/<name>/plugin.yaml)."""
    if not re.fullmatch(r"[a-z][a-z0-9_-]*", name):
        raise typer.Exit(
            f"invalid plugin name {name!r}: use lowercase letters, digits, '-' or '_', "
            "starting with a letter"
        )
    config = _load_config()
    pipe = _pipeline(config)
    if pipe.registry.get(name) is not None:
        raise typer.Exit(f"plugin {name!r} already exists")
    plugin_dir = Path(__file__).resolve().parent / "plugins" / name
    if plugin_dir.exists():
        raise typer.Exit(f"directory {plugin_dir} already exists")
    template = Path(__file__).resolve().parent / "plugins" / "TEMPLATE" / "plugin.template.yaml"
    if not template.exists():
        raise typer.Exit(f"template not found: {template}")
    plugin_dir.mkdir(parents=True)
    manifest = plugin_dir / "plugin.yaml"
    manifest.write_text(template.read_text().replace("__NAME__", name))
    typer.echo(f"created {manifest}")
    typer.echo("next steps:")
    typer.echo(f"  1. edit {manifest} (description, kind, command, install spec)")
    typer.echo(f"  2. pifbif plugins info {name}")
    typer.echo(f"  3. pifbif plugins install {name}")


@plugins_app.command("install")
def plugins_install(
    name: str = typer.Argument(..., help="Plugin name"),
    quiet: bool = typer.Option(
        False, "--quiet",
        help="Capture subprocess output instead of streaming it live "
             "(default: stream on a TTY, capture when piped)",
    ),
) -> None:
    """Install a plugin (provision env/downloads best-effort, mark installed).

    On a TTY the provisioning commands (conda, pip, git, ...) run with
    inherited stdio so their native progress output renders live; ``--quiet``
    captures output instead (written to cache/logs/).
    """
    config = _load_config()
    pipe = _pipeline(config)
    p = pipe.registry.get(name)
    if p is None:
        raise typer.Exit(f"unknown plugin {name!r}")
    stream = (not quiet) and sys.stdout.isatty()
    ok, notes = install_plugin(p, pipe.config, stream=stream)
    for n in notes:
        if stream and n.startswith("running: "):
            continue  # already printed as a $ header
        typer.echo(f"  {n}")
    if not ok:
        raise typer.Exit(f"install failed for {name!r}")
    typer.echo(f"installed {name} (installed={'yes' if is_installed(p, pipe.config) else 'no'})")


@plugins_app.command("uninstall")
def plugins_uninstall(
    name: str = typer.Argument(..., help="Plugin name"),
    purge: bool = typer.Option(
        False, "--purge",
        help="Also remove the clone (plugin_dir/source) and downloads",
    ),
) -> None:
    """Uninstall a plugin (remove marker + conda env; --purge also removes clone/downloads)."""
    config = _load_config()
    pipe = _pipeline(config)
    p = pipe.registry.get(name)
    if p is None:
        raise typer.Exit(f"unknown plugin {name!r}")
    ok, msg = uninstall_plugin(p, purge=purge, config=pipe.config)
    typer.echo(msg)
    if not ok:
        raise typer.Exit(1)


def _parse_set(pairs: list[str] | None) -> dict[str, str]:
    """Parse repeatable ``--set key=value`` options into an overrides dict."""
    overrides: dict[str, str] = {}
    for pair in pairs or []:
        if "=" not in pair:
            raise typer.Exit(f"bad --set value {pair!r}: expected key=value")
        key, value = pair.split("=", 1)
        key = key.strip()
        if not key:
            raise typer.Exit(f"bad --set value {pair!r}: empty key")
        overrides[key] = value
    return overrides


def _print_pipeline_result(result) -> None:
    """Print the per-step table for a pipeline run (and quarantine info on failure).

    The plugin column shows the step alias (``as:`` name, or the plugin name
    when the step has no alias).
    """
    typer.echo(f"pipeline {result.name}: {result.status}")
    typer.echo(f"{'step':<5} {'plugin':<16} {'status':<8} {'outputs':<48} error")
    for i, s in enumerate(result.steps, start=1):
        outs = ", ".join(f"{k}={v}" for k, v in s.outputs.items()) or "-"
        typer.echo(f"{i:<5} {s.alias:<16} {s.status:<8} {outs:<48} {s.error or ''}")
    if result.status != "ok":
        typer.echo(f"failed at step: {result.failed_step}")
        if result.failures_dir is not None:
            typer.echo(f"failed artifacts quarantined to: {result.failures_dir}")


@app.command()
def run(
    name: str = typer.Argument(..., help="Pipeline, plugin, or chain name"),
    run_id: str = typer.Argument(
        None, help="Record id, or batch id for batch pipelines (e.g. P00533)"
    ),
    set_: list[str] = typer.Option(
        None, "--set",
        help="Setting override key=value (repeatable); applies to pipeline steps "
             "and, for adapter-based plugins, to their settings",
    ),
    auto_create_env: bool | None = typer.Option(
        None, "--auto-create-env/--no-auto-create-env",
        help="Auto-create a missing plugin conda env at run time (env-only: no "
             "clones/downloads). Default: .pifbif.yaml 'auto_create_envs' / "
             "'plugins.<name>.auto_create_envs' (on unless disabled)",
    ),
) -> None:
    """Run a pipeline or a single installed plugin on a record."""
    config = _load_config()
    pipe = _pipeline(config)
    overrides = _parse_set(set_)
    if name in pipelines_mod.list_pipelines(pipe.config):
        if run_id is None:
            raise typer.Exit(f"record or batch id required: pifbif run {name} <id>")
        spec = pipelines_mod.load_pipeline(name, pipe.config)
        if spec.get("batch"):
            batch = _load_batch(config, run_id)
            if batch is None:
                raise typer.Exit(
                    f"no batch {run_id!r} (run `pifbif gather` with a multi-record "
                    "query first; it prints the batch id)"
                )
            missing = [
                rid for rid in batch.get("record_ids", [])
                if not (pipe.config.cache_dir / "records" / rid / "record.json").exists()
            ]
            if missing:
                raise typer.Exit(
                    f"batch {run_id!r} is missing cached records: {', '.join(missing[:5])}"
                )
            records = [_load_record(config, rid) for rid in batch["record_ids"]]
            try:
                result = pipelines_mod.run_batch_pipeline(
                    name, records, pipe.config, pipe.http, pipe.registry,
                    overrides=overrides, batch_id=batch.get("batch_id", run_id),
                    auto_create_env=auto_create_env,
                )
            except (pipelines_mod.PipelineError, AdapterError) as exc:
                raise typer.Exit(f"pipeline {name!r} failed: {exc}") from exc
            _print_pipeline_result(result)
            if result.status != "ok":
                raise typer.Exit(1)
            return
        rec = _load_record(config, run_id)
        try:
            result = pipelines_mod.run_pipeline(
                name, rec, pipe.config, pipe.http, pipe.registry, overrides=overrides,
                auto_create_env=auto_create_env,
            )
        except (pipelines_mod.PipelineError, AdapterError) as exc:
            raise typer.Exit(f"pipeline {name!r} failed: {exc}") from exc
        _print_pipeline_result(result)
        if result.status != "ok":
            raise typer.Exit(1)
        return
    plugin = pipe.registry.get(name)
    if plugin is None:
        raise typer.Exit(f"unknown plugin or chain {name!r}")
    if run_id is None:
        raise typer.Exit(f"record id required: pifbif run {name} <record_id>")
    rec = _load_record(config, run_id)
    if plugin.is_external and not is_installed(plugin, pipe.config):
        raise typer.Exit(
            f"plugin {name!r} not installed; run `pifbif plugins install {name}` first"
        )
    ctx = PluginContext(
        pipe.config, pipe.http, record=rec,
        settings=pipe.config.user_plugin_settings(name),
        overrides=overrides,
    )
    pipe.runner.auto_create_env = auto_create_env
    result = pipe.runner.run(plugin, rec, ctx)
    d = pipe.config.cache_dir / "records" / rec.record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    detail = f" ({result.error})" if result.error else ""
    typer.echo(f"{name}: {result.status}{detail}")


@app.command()
def pipelines() -> None:
    """List pipeline definitions (pipelines/*.yaml) with their steps."""
    config = _load_config()
    pipe = _pipeline(config)
    names = pipelines_mod.list_pipelines(pipe.config)
    if not names:
        typer.echo("no pipelines found (add pipelines/<name>.yaml)")
        return
    for name in names:
        try:
            spec = pipelines_mod.load_pipeline(name, pipe.config)
        except pipelines_mod.PipelineError as exc:
            typer.echo(f"{name}: INVALID ({exc})")
            continue
        steps = spec.get("steps", [])
        summary = " -> ".join(str(s.get("as") or s.get("plugin")) for s in steps)
        typer.echo(f"{name}: {summary}")
        if spec.get("description"):
            typer.echo(f"    {spec['description']}")


@app.command()
def version() -> None:
    """Show the PIFBIF version."""
    typer.echo(f"pifbif {__version__}")


def main() -> None:
    app()


if __name__ == "__main__":
    main()
