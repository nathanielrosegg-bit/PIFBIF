"""PIFBIF main configuration.

Resolution order for every value:
    1. Explicit argument / constructor value
    2. Environment variable (PIFBIF_*)
    3. Default

All filesystem traffic is confined to ``cache/`` (internal, machine-readable)
and ``exports/`` (user-facing outputs), per the project principles in AGENTS.md.
"""

from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from pathlib import Path

import yaml

__all__ = [
    "HttpConfig",
    "UniProtConfig",
    "InterproConfig",
    "PfamConfig",
    "StringConfig",
    "KeggConfig",
    "BrendaConfig",
    "AlphaFoldConfig",
    "PdbConfig",
    "PdbeConfig",
    "MobidbConfig",
    "OmaConfig",
    "IntactConfig",
    "ReactomeConfig",
    "QuickgoConfig",
    "ClinvarConfig",
    "TaxonomyConfig",
    "EpmcConfig",
    "OpenalexConfig",
    "HpaConfig",
    "ChembConfig",
    "SourcesConfig",
    "Config",
    "ProjectPaths",
]

log = logging.getLogger("pifbif.config")

# Per-user plugin settings file (gitignored): PIFBIF_ROOT/.pifbif.yaml
USER_SETTINGS_FILE = ".pifbif.yaml"

# Per-plugin keys in ``.pifbif.yaml`` that are NOT adapter settings. They are
# consumed elsewhere (at plugin construction) and must not leak into the
# adapter's settings stack (where they would warn as unknown settings).
RESERVED_PLUGIN_KEYS = ("conda_env", "auto_create_envs")


def _load_user_settings(root: Path) -> dict:
    """Load ``<root>/.pifbif.yaml``; ``{}`` if absent, unreadable, or not a mapping."""
    path = Path(root) / USER_SETTINGS_FILE
    if not path.exists():
        return {}
    try:
        data = yaml.safe_load(path.read_text()) or {}
    except (OSError, yaml.YAMLError) as exc:
        log.warning("cannot read user settings %s: %s", path, exc)
        return {}
    if not isinstance(data, dict):
        log.warning("user settings %s must be a mapping; ignoring", path)
        return {}
    return data


def _project_root() -> Path:
    """PIFBIF project root: env override, else the directory containing pifbif/."""
    env = os.environ.get("PIFBIF_ROOT")
    if env:
        return Path(env)
    return Path(__file__).resolve().parent.parent


def _env_float(name: str, default: float) -> float:
    try:
        return float(os.environ.get(name, default))
    except ValueError:
        return default


def _env_int(name: str, default: int) -> int:
    try:
        return int(os.environ.get(name, default))
    except ValueError:
        return default


@dataclass
class HttpConfig:
    """HTTP client behaviour (shared by all data-source plugins)."""

    user_agent: str = field(
        default_factory=lambda: os.environ.get("PIFBIF_USER_AGENT", "PIFBIF/0.1 (conda)")
    )
    timeout: float = field(default_factory=lambda: _env_float("PIFBIF_HTTP_TIMEOUT", 30.0))
    retries: int = field(default_factory=lambda: _env_int("PIFBIF_HTTP_RETRIES", 2))
    retry_backoff: float = 1.5  # seconds, multiplied per retry attempt
    min_interval: float = field(
        default_factory=lambda: _env_float("PIFBIF_HTTP_MIN_INTERVAL", 0.25)
    )
    use_cache: bool = field(
        default_factory=lambda: not os.environ.get("PIFBIF_NO_CACHE")
    )


@dataclass
class UniProtConfig:
    base_url: str = "https://rest.uniprot.org"
    search_size: int = 5
    max_references: int = 200  # literature references kept per record (0 = all)
    enabled: bool = True  # UniProt can be turned off manually (--exclude uniprot)


@dataclass
class UniparcConfig:
    base_url: str = "https://rest.uniprot.org"
    enabled: bool = True  # sequence-identity fallback (UniParc checksum search)


@dataclass
class PfamConfig:
    base_url: str = "https://www.ebi.ac.uk/pfam/api"
    max_hits: int = 50  # cap on family/HMM hits kept per record


@dataclass
class InterproConfig:
    base_url: str = "https://www.ebi.ac.uk/interpro"
    source_database: str = "uniprot"  # 'reviewed' | 'uniprot' | 'unreviewed'
    max_entries: int = 25  # cap on per-entry detail lookups
    fetch_summary: bool = True  # GET /api/protein/<db>/<acc>/entry summary


@dataclass
class StringConfig:
    base_url: str = "https://string-db.org/api"
    max_interactions: int = 100  # keep top-N by combined score
    species: str | None = None  # NCBI taxon id override; None = auto from record


@dataclass
class KeggConfig:
    base_url: str = "https://rest.kegg.jp"
    enabled: bool = True


@dataclass
class BrendaConfig:
    # REST v1 API (token-gated; free registration). The legacy SOAP API is
    # not used. Endpoint shapes are parsed defensively.
    base_url: str = "https://rest.brenda-enzymes.org/api/v1"
    # BRENDA requires a token (free registration). Empty string disables the plugin.
    token: str = field(
        default_factory=lambda: os.environ.get("PIFBIF_BRENDA_TOKEN", "")
    )


@dataclass
class AlphaFoldConfig:
    base_url: str = "https://alphafold.ebi.ac.uk/api"


@dataclass
class PdbConfig:
    # RCSB search API (POST) + entry-data API (GET).
    search_url: str = "https://search.rcsb.org/rcsbsearch/v2/query"
    entry_url: str = "https://data.rcsb.org/rest/v1/core/entry"
    max_entries: int = 15  # entry summaries fetched per protein


@dataclass
class PdbeConfig:
    base_url: str = "https://www.ebi.ac.uk/pdbe/api"
    max_entries: int = 10  # best structures kept per protein


@dataclass
class MobidbConfig:
    base_url: str = "https://mobidb.org/api/v1"


@dataclass
class OmaConfig:
    base_url: str = "https://omabrowser.org/api"
    max_orthologs: int = 50


@dataclass
class IntactConfig:
    base_url: str = (
        "https://www.ebi.ac.uk/Tools/webservices/psicquic/intact"
        "/webservices/current/search"
    )
    max_interactions: int = 100


@dataclass
class ReactomeConfig:
    # Pathway membership is read from UniProt's Reactome cross-references:
    # the ContentService mapping endpoint was removed (verified 2026-12).
    max_pathways: int = 50


@dataclass
class QuickgoConfig:
    base_url: str = "https://www.ebi.ac.uk/QuickGO/services"
    max_terms: int = 50  # GO annotations kept per protein (QuickGO pages cap at 100)


@dataclass
class ClinvarConfig:
    max_variants: int = 25
    max_diseases: int = 10


@dataclass
class TaxonomyConfig:
    enabled: bool = True


@dataclass
class EpmcConfig:
    base_url: str = "https://www.ebi.ac.uk/europepmc/webservices/rest"
    max_references: int = 25


@dataclass
class OpenalexConfig:
    base_url: str = "https://api.openalex.org"
    max_references: int = 15
    # Optional e-mail for OpenAlex's polite pool (higher rate limits).
    mailto: str = field(
        default_factory=lambda: os.environ.get("PIFBIF_OPENALEX_MAILTO", "")
    )


@dataclass
class HpaConfig:
    base_url: str = "https://www.proteinatlas.org/search"


@dataclass
class ChembConfig:
    base_url: str = "https://www.ebi.ac.uk/chembl/api/data"
    max_targets: int = 5
    max_mechanisms: int = 10


@dataclass
class SourcesConfig:
    uniprot: UniProtConfig = field(default_factory=UniProtConfig)
    uniparc: UniparcConfig = field(default_factory=UniparcConfig)
    interpro: InterproConfig = field(default_factory=InterproConfig)
    pfam: PfamConfig = field(default_factory=PfamConfig)
    string: StringConfig = field(default_factory=StringConfig)
    kegg: KeggConfig = field(default_factory=KeggConfig)
    brenda: BrendaConfig = field(default_factory=BrendaConfig)
    alphafold: AlphaFoldConfig = field(default_factory=AlphaFoldConfig)
    pdb: PdbConfig = field(default_factory=PdbConfig)
    pdbe: PdbeConfig = field(default_factory=PdbeConfig)
    mobidb: MobidbConfig = field(default_factory=MobidbConfig)
    oma: OmaConfig = field(default_factory=OmaConfig)
    intact: IntactConfig = field(default_factory=IntactConfig)
    reactome: ReactomeConfig = field(default_factory=ReactomeConfig)
    quickgo: QuickgoConfig = field(default_factory=QuickgoConfig)
    clinvar: ClinvarConfig = field(default_factory=ClinvarConfig)
    taxonomy: TaxonomyConfig = field(default_factory=TaxonomyConfig)
    epmc: EpmcConfig = field(default_factory=EpmcConfig)
    openalex: OpenalexConfig = field(default_factory=OpenalexConfig)
    hpa: HpaConfig = field(default_factory=HpaConfig)
    chembl: ChembConfig = field(default_factory=ChembConfig)


@dataclass
class ProjectPaths:
    """Filesystem layout. Temp/internal data -> cache/, user output -> exports/."""

    root: Path
    cache_dir: Path | None = None
    exports_dir: Path | None = None

    def __post_init__(self) -> None:
        self.root = Path(self.root)
        env_cache = os.environ.get("PIFBIF_CACHE_DIR")
        env_exports = os.environ.get("PIFBIF_EXPORTS_DIR")
        self.cache_dir = Path(self.cache_dir or env_cache or self.root / "cache")
        self.exports_dir = Path(self.exports_dir or env_exports or self.root / "exports")

    def ensure(self) -> ProjectPaths:
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.exports_dir.mkdir(parents=True, exist_ok=True)
        return self


@dataclass
class Config:
    """Top-level PIFBIF configuration object passed through the pipeline."""

    paths: ProjectPaths = field(default_factory=lambda: ProjectPaths(_project_root()))
    http: HttpConfig = field(default_factory=HttpConfig)
    sources: SourcesConfig = field(default_factory=SourcesConfig)

    def __post_init__(self) -> None:
        self._user_settings: dict | None = None

    @classmethod
    def load(cls, root: str | os.PathLike | None = None) -> Config:
        cfg = cls()
        if root is not None:
            cfg.paths = ProjectPaths(root)
        cfg.paths.ensure()
        return cfg

    # convenience accessors ---------------------------------------------------
    @property
    def cache_dir(self) -> Path:
        return self.paths.cache_dir

    @property
    def exports_dir(self) -> Path:
        return self.paths.exports_dir

    # user settings (PIFBIF_ROOT/.pifbif.yaml) ---------------------------------
    @property
    def user_settings_path(self) -> Path:
        """Path of the per-user settings file (``PIFBIF_ROOT/.pifbif.yaml``)."""
        return self.paths.root / USER_SETTINGS_FILE

    @property
    def user_settings(self) -> dict:
        """Parsed ``.pifbif.yaml`` contents (``{}`` if absent or invalid)."""
        if self._user_settings is None:
            self._user_settings = _load_user_settings(self.paths.root)
        return self._user_settings

    def _raw_plugin_settings(self, name: str) -> dict:
        """The raw ``plugins.<name>`` mapping (``{}`` if absent or not a mapping)."""
        plugins = self.user_settings.get("plugins")
        if not isinstance(plugins, dict):
            return {}
        val = plugins.get(name)
        return val if isinstance(val, dict) else {}

    def user_plugin_settings(self, name: str) -> dict:
        """User settings for one plugin: the ``plugins.<name>`` mapping, minus
        reserved keys (e.g. ``conda_env``) that are consumed elsewhere."""
        raw = self._raw_plugin_settings(name)
        return {k: v for k, v in raw.items() if k not in RESERVED_PLUGIN_KEYS}

    def conda_env_override(self, name: str) -> str | None:
        """Per-machine conda env override for a plugin.

        Returns ``plugins.<name>.conda_env`` from ``.pifbif.yaml`` when it is a
        non-empty string, else ``None`` (the manifest's canonical env applies).
        """
        env = self._raw_plugin_settings(name).get("conda_env")
        return env if isinstance(env, str) and env else None

    def auto_create_envs(self, name: str | None = None) -> bool:
        """Whether a missing plugin conda env may be auto-created at run time.

        Resolution (highest precedence first):

        1. ``plugins.<name>.auto_create_envs`` in ``.pifbif.yaml`` (per-plugin,
           e.g. opt out of the multi-GB BOLTZ2 stack);
        2. top-level ``auto_create_envs`` in ``.pifbif.yaml`` (global);
        3. default: ``True``.

        The CLI ``--no-auto-create-env`` flag overrides per invocation (see
        ``PluginRunner.auto_create_env``). Non-boolean values are ignored.
        """
        if name is not None:
            val = self._raw_plugin_settings(name).get("auto_create_envs")
            if isinstance(val, bool):
                return val
        val = self.user_settings.get("auto_create_envs")
        if isinstance(val, bool):
            return val
        return True

    def plugin_enabled(self, name: str) -> bool:
        """Whether a named optional source is usable with the current config."""
        if name == "brenda":
            return bool(self.sources.brenda.token)
        if name == "kegg":
            return self.sources.kegg.enabled
        if name == "taxonomy":
            return self.sources.taxonomy.enabled
        return True
