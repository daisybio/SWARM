# backend/main.py

import json
import os
import shutil
import subprocess
import time
import traceback
from dataset_management import DatasetRegistry
from dataset_structure import Params, DatasetFactory
from grn_utils import GrnEvaluationUtils
from contextlib import asynccontextmanager
from enum import Enum
from pathlib import Path
from urllib.parse import quote
from typing import Any, Dict, List, Optional
from uuid import UUID, uuid4

import numpy as np
import pandas as pd
import scanpy as sc
import uvicorn
from app import calculate_scores_helper
import geojson_cache
import spatial_correlation
from models import (
    UploadRequest,
    UploadResponse,
    OutputFiles,
    FilesInput,
    DatasetType,
)

# merit
import re

# ---------------------------------
# Third-Party (FastAPI / Starlette)
# ---------------------------------
from fastapi import (
    Depends,
    FastAPI,
    File,
    Form,
    HTTPException,
    Query,
    Request,
    Response,
    UploadFile,
)
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.gzip import GZipMiddleware
from fastapi.exceptions import RequestValidationError
from fastapi.responses import FileResponse, JSONResponse
from fastapi_sessions.backends.implementations import InMemoryBackend
from fastapi_sessions.frontends.implementations import (
    CookieParameters,
    SessionCookie,
)
from fastapi_sessions.session_verifier import SessionVerifier
from pydantic import BaseModel as PydanticBaseModel
from pydantic import EmailStr
from starlette.responses import RedirectResponse
from datetime import datetime, timedelta
import asyncio
from scipy import sparse
from dotenv import load_dotenv

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

# Secrets live in backend/.env, which is gitignored and never baked into the
# Docker image (see .dockerignore) — each deployment (devcontainer, prod
# server) creates its own local copy with a real, unshared secret.
load_dotenv(Path(__file__).resolve().parent / ".env")

SESSION_SECRET_KEY = os.getenv("SESSION_SECRET_KEY")
if not SESSION_SECRET_KEY:
    raise RuntimeError(
        "SESSION_SECRET_KEY is not set. Create backend/.env (see "
        "backend/.env.example) with a real secret, e.g.:\n"
        '  python -c "import secrets; print(secrets.token_hex(32))"'
    )

# Base folder for all uploads (created on startup).
# Use path relative to this file to avoid depending on current working dir.
# Store uploads inside the backend package directory to avoid depending on
# the current working directory (which may be different when running via
# devcontainers, docker, or production). This ensures the path is
# repository-relative and writable by the runtime user.
BASE_UPLOAD_DIR = Path(__file__).resolve().parent / "uploads"
try:
    BASE_UPLOAD_DIR.mkdir(parents=True, exist_ok=True)
except PermissionError:
    # Fall back to a writable temp directory if creation fails due to
    # host mount permissions. This keeps the server running while
    # surfacing a clear warning in the logs.
    import tempfile
    fallback = Path(tempfile.mkdtemp(prefix="swarm-uploads-"))
    print(f"Warning: cannot create {BASE_UPLOAD_DIR}; using fallback {fallback}")
    BASE_UPLOAD_DIR = fallback

# Allow configuring CORS origins via environment variable (comma-separated).
# Example: ALLOWED_ORIGINS="https://myapp.com,https://staging.myapp.com"
ALLOWED_ORIGINS = [
    o.strip()
    for o in os.getenv(
        "ALLOWED_ORIGINS",
        "http://localhost:4200,http://127.0.0.1:4200,http://localhost:4201,http://127.0.0.1:4201,http://localhost:4204,http://127.0.0.1:4204"
    ).split(",")
    if o.strip()
]

# Optional maximum file size in megabytes (None disables size check).
# Adjust to your needs; set to e.g. 500 for 500 MB or leave as None.
MAX_FILE_MB: Optional[int] = 5000

# How many analysis pipelines may run at once.
#
# Without a cap, every concurrent upload starts its own chain of Python/R subprocesses
# immediately. `asyncio.to_thread` uses the default executor, which allows up to
# min(32, cpu_count + 4) threads, so ~32 pipelines could be in flight — each spawning
# subprocesses that, before the thread pinning added in Dockerfile.backend, each sized their
# BLAS pool to the whole host. Even with BLAS pinned, the memory cost alone is prohibitive:
# each stage holds a full AnnData in memory (a multiome adata here is ~1.5 GB), so a handful
# of simultaneous multiome uploads can exhaust RAM and get something OOM-killed — and the
# OOM killer picks by size, so it tends to kill a legitimate large job rather than the
# request that caused the pile-up.
#
# The FastAPI event loop shares the machine with these subprocesses, so an unbounded pile-up
# does not just slow uploads down: /api/datasets, /api/geojson and session creation become
# unresponsive for users who are not running anything at all. Bounding concurrency converts
# "the whole site degrades" into "your job waits its turn", which is both fairer and far
# easier to explain to a user.
#
# 2 is deliberately conservative: pipeline stages are already internally parallel, so a
# couple of concurrent jobs is usually enough to keep the machine busy. Raise it via
# SWARM_MAX_CONCURRENT_PIPELINES once you know your host's RAM headroom.
MAX_CONCURRENT_PIPELINES = max(1, int(os.getenv("SWARM_MAX_CONCURRENT_PIPELINES", "2")))

# Created lazily: instantiating an asyncio primitive at import time can bind it to the wrong
# event loop (uvicorn creates its own), which would make it silently ineffective.
_pipeline_semaphore: Optional[asyncio.Semaphore] = None


def get_pipeline_semaphore() -> asyncio.Semaphore:
    """Return the process-wide pipeline gate, creating it on first use."""
    global _pipeline_semaphore
    if _pipeline_semaphore is None:
        _pipeline_semaphore = asyncio.Semaphore(MAX_CONCURRENT_PIPELINES)
    return _pipeline_semaphore

# TTL cache for per-(dataset,gene) expression min/max stats.
# Key: (dataset_id, normalized_gene)
# Value: {"min": float, "max": float, "expires_at": datetime}
GENE_STATS_CACHE: Dict[tuple[str, str], Dict[str, Any]] = {}
GENE_STATS_CACHE_TTL_SECONDS = 600

class BaseModel(PydanticBaseModel):
    class Config:
        arbitrary_types_allowed = True


class SessionData(BaseModel):
    username: str
    adata_path: str = None
    genie_network_path: str | None = None
    sponge_network_path: str | None = None
    current_dataset_id: str | None = None
    created_at: datetime = None

    def __init__(self, **data: Any):
        super().__init__(**data)
        if self.created_at is None:
            self.created_at = datetime.utcnow()



class BasicVerifier(SessionVerifier[UUID, SessionData]):
    def __init__(
        self,
        *,
        identifier: str,
        auto_error: bool,
        backend: InMemoryBackend[UUID, SessionData],
        auth_http_exception: HTTPException,
    ):
        self._identifier = identifier
        self._auto_error = auto_error
        self._backend = backend
        self._auth_http_exception = auth_http_exception

    @property
    def identifier(self):
        return self._identifier

    @property
    def backend(self):
        return self._backend

    @property
    def auto_error(self):
        return self._auto_error

    @property
    def auth_http_exception(self):
        return self._auth_http_exception

    def verify_session(self, model: SessionData) -> bool:
        """If the session exists, it is valid"""
        return True


# Simple models for path parameters used in specific endpoints
class AnnDataPath(BaseModel):
    path: str


class SpongeNetworksPath(BaseModel):
    path: str


class GenieNetworkPath(BaseModel):
    path: str


# =============================================================================
# Application & Registry
# =============================================================================
dataset_registry: Optional[DatasetRegistry] = None

# =============================================================================
# Built-in Default Datasets List
# Edit this single list to configure which default datasets SWARM loads.
# Paths, scores, and metadata are automatically inferred from the dataset directory and its config.json.
# =============================================================================
DEFAULT_DATASETS = [
    {
        "id": "builtin_main",
        "alias": "BRCA (Visium)",
        "dir": "data/brca_visium",
        "description": "Pre-configured spatial transcriptomics dataset (BRCA Visium)",
        "organism": "human",
    },
    {
        "id": "builtin_visual_cortex",
        "alias": "Visual Cortex (Visium)",
        "dir": "data/visual_cortex",
        "description": "Mouse Visual Cortex spatial transcriptomics dataset",
        "organism": "mouse",
    },
    {
        "id": "builtin_heart_multiome",
        "alias": "Heart (Multiome - Measured)",
        "dir": "data/heart",
        "config_file": "config.json",
        "geojson_file": "hexagons_measured.geojson",
        "description": "Human Heart Cell Atlas (Multiome - Measured Expression & Scores)",
        "organism": "human",
    },
    {
        "id": "builtin_heart_tangram",
        "alias": "Heart (Multiome - Tangram)",
        "dir": "data/heart",
        "config_file": "config_tangram.json",
        "geojson_file": "hexagons.geojson",
        "description": "Human Heart Cell Atlas (Multiome - Tangram Projected Expression & ChromVAR)",
        "organism": "human",
    }
]

# Lifespan event handler
@asynccontextmanager
async def lifespan(app: FastAPI):
    # Startup
    global dataset_registry
    if dataset_registry is None:
        dataset_registry = DatasetRegistry()

    base_path = Path(__file__).parent  # backend/ directory

    for ds_conf in DEFAULT_DATASETS:
        dataset_id = ds_conf["id"]
        alias = ds_conf["alias"]
        ds_dir = base_path / ds_conf.get("dir", "data")
        description = ds_conf.get("description", "")
        organism = ds_conf.get("organism")

        if not ds_dir.exists():
            print(f"✗ Default dataset dir not found: {ds_dir}")
            continue

        # Look for config file in dataset directory
        config_filename = ds_conf.get("config_file")
        if config_filename:
            explicit_config = ds_dir / config_filename
            config_files = [explicit_config] if explicit_config.exists() else []
        else:
            config_files = list(ds_dir.glob("config.json")) or list(ds_dir.glob("*config*.json"))
        if config_files:
            try:
                dataset_registry.register_builtin_from_config(
                    config_file=config_files[0],
                    dataset_id=dataset_id,
                    alias=alias,
                    description=description,
                    organism=organism,
                )
                continue
            except Exception as e:
                print(f"⚠ Failed to register {dataset_id} from config ({e}), falling back to direct files...")

        # Fallback: Infer directly from files in directory (e.g. data/ root)
        ds_adata = ds_dir / "adata.h5ad"
        if not ds_adata.exists():
            h5ad_files = list(ds_dir.rglob("*scores*.h5ad")) or list(ds_dir.glob("*.h5ad"))
            ds_adata = h5ad_files[0] if h5ad_files else ds_adata

        ds_genie = ds_dir / "genie_network_filt.csv"
        if not ds_genie.exists():
            genie_files = list(ds_dir.rglob("*genie*.csv"))
            ds_genie = genie_files[0] if genie_files else ds_genie

        ds_sponge = ds_dir / "sponge_network_smaller.csv"
        if not ds_sponge.exists():
            sponge_files = list(ds_dir.rglob("*sponge*.csv"))
            ds_sponge = sponge_files[0] if sponge_files else ds_sponge

        # A Parquet copy next to the CSV (same name) is read instead of the CSV
        if ds_genie.with_suffix(".parquet").exists():
            ds_genie = ds_genie.with_suffix(".parquet")
        if ds_sponge.with_suffix(".parquet").exists():
            ds_sponge = ds_sponge.with_suffix(".parquet")

        if ds_adata.exists():
            # Same loader as with a config, from a config made up of the files found
            dataset_registry.register_builtin(
                config={
                    "dataset": "Visium",
                    "output_files": {
                        "adata_path": str(ds_adata),
                        "genie_network_path": str(ds_genie) if ds_genie.exists() else None,
                        "sponge_network_path": str(ds_sponge) if ds_sponge.exists() else None,
                    },
                },
                base_dir=ds_dir,
                dataset_id=dataset_id,
                alias=alias,
                description=description,
                organism=organism,
            )
            print(f"✓ Registered default dataset {dataset_id} directly from files")
        else:
            print(f"✗ Builtin adata not found for {dataset_id} at {ds_adata}")

    # Every other folder in data/ with a config is a builtin dataset too (e.g. copied pipeline
    # results), registered as builtin_<folder> under the config's alias
    data_dir = base_path / "data"
    listed_dirs = {(base_path / ds_conf.get("dir", "data")).resolve() for ds_conf in DEFAULT_DATASETS}
    for ds_dir in sorted(data_dir.iterdir()) if data_dir.is_dir() else []:
        if not ds_dir.is_dir() or ds_dir.resolve() in listed_dirs:
            continue
        config_files = [ds_dir / "config.json"] if (ds_dir / "config.json").exists() else sorted(ds_dir.glob("job_*_config.json"))
        if not config_files:
            continue
        try:
            dataset_registry.register_builtin_from_config(config_file=config_files[0], dataset_id=f"builtin_{ds_dir.name}")
        except Exception as e:
            print(f"✗ Failed to register builtin dataset from {ds_dir}: {e}")

    asyncio.create_task(cleanup_expired_sessions())
    yield
    # Shutdown
    pass

app = FastAPI(lifespan=lifespan)

# CORS: allow only expected frontend origins (configurable).
app.add_middleware(
    CORSMiddleware,
    allow_origins=ALLOWED_ORIGINS,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
    expose_headers=["X-Gene-Canonical", "X-Gene-Var-Name", "X-Gene-Matched-By", "X-Error-Code"],
)

# GZip compression for large responses (GeoJSON, tables, csv/json)
app.add_middleware(GZipMiddleware, minimum_size=1000)

# Uses UUID
COOKIE_SECURE = os.environ.get("COOKIE_SECURE", "false").lower() == "true"
cookie_params = CookieParameters(secure=COOKIE_SECURE, httponly=True, samesite="lax")

cookie = SessionCookie(
    cookie_name="cookie",
    identifier="general_verifier",
    auto_error=True,
    secret_key=SESSION_SECRET_KEY,
    cookie_params=cookie_params,
)
# fastapi_sessions keeps SameSite as a str-Enum and Starlette formats it with f"{value}", which on
# Python >= 3.11 gives "SameSiteEnum.lax" (invalid -> browsers ignore the attribute). Store the plain
# string so the header reads "SameSite=lax".
cookie.cookie_params.samesite = cookie_params.samesite.value  # type: ignore[assignment]
backend = InMemoryBackend[UUID, SessionData]()


async def _read_or_restore_session(session_id: UUID) -> "SessionData":
    """Return the session for this cookie, recreating it if the in-memory store lost it.

    Sessions live in an InMemoryBackend, so a backend restart drops them while the browser
    keeps its cookie; backend.read() then returns None. The username is the session id, so
    restoring under the same id keeps ownership checks (owner == username) intact.
    """
    session_data = await backend.read(session_id)
    if session_data is None:
        session_data = SessionData(username=str(session_id))
        await backend.create(session_id, session_data)
    return session_data

verifier = BasicVerifier(
    identifier="general_verifier",
    auto_error=True,
    backend=backend,
    auth_http_exception=HTTPException(
        status_code=403, detail="invalid session"
    ),
)

# -----------------------------------------------------------------------------
# Utility helpers
# In-memory LRU cache for loaded AnnData objects: path -> (mtime, AnnData)
_ADATA_CACHE: Dict[str, tuple] = {}
_MAX_ADATA_CACHE_SIZE = 6
_ADATA_SIZES: Dict[str, int] = {}  # path -> estimated in-memory bytes of the cached AnnData
# Share of the container/cgroup memory limit the cached AnnData objects may use together; the rest is
# headroom for pipelines, request buffers and the one object being loaded.
_ADATA_CACHE_MEM_FRACTION = float(os.environ.get("SWARM_ADATA_CACHE_MEM_FRACTION", "0.7"))


def _memory_limit_bytes() -> Optional[int]:
    """Memory limit of this container (cgroup v2 / v1), or SWARM_MEM_LIMIT_BYTES; None if unlimited."""
    env = os.environ.get("SWARM_MEM_LIMIT_BYTES")
    if env:
        return int(env)
    for f in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        try:
            v = Path(f).read_text().strip()
            if v != "max" and int(v) < (1 << 50):
                return int(v)
        except (OSError, ValueError):
            pass
    return None


def _estimate_adata_bytes(path: str) -> int:
    """Uncompressed size of all arrays in an h5ad (what it takes in memory; read from metadata only)."""
    import h5py
    total = 0
    with h5py.File(path, "r") as f:
        def visit(_name, obj):
            nonlocal total
            if isinstance(obj, h5py.Dataset):
                total += int(obj.size) * obj.dtype.itemsize
        f.visititems(visit)
    return total


def _evict_adata_for(new_bytes: int) -> None:
    """Drop the oldest cached AnnData objects until `new_bytes` more fit in the cache's memory budget."""
    limit = _memory_limit_bytes()
    if limit is None:
        return
    budget = limit * _ADATA_CACHE_MEM_FRACTION
    dropped = False
    while _ADATA_CACHE and sum(_ADATA_SIZES.get(k, 0) for k in _ADATA_CACHE) + new_bytes > budget:
        oldest_key = next(iter(_ADATA_CACHE))
        del _ADATA_CACHE[oldest_key]
        _ADATA_SIZES.pop(oldest_key, None)
        dropped = True
        print(f"[CACHE EVICT] dropped {oldest_key} (limit {limit / 2**30:.0f} GiB, need {new_bytes / 2**30:.1f} GiB)")
    if dropped:
        import gc
        gc.collect()

def _load_adata_cached(file_path: str) -> sc.AnnData:
    """Load AnnData with in-memory caching to avoid expensive disk re-reads on every request."""

    if file_path is None:
        # Fall back to the first available builtin dataset if none is set yet
        builtins = dataset_registry.get_all_datasets(as_dict=True).get("builtin", {}) if dataset_registry else {}
        for dataset_dict in builtins.values():
            candidate = dataset_dict.get("adata_path")
            if candidate and Path(candidate).exists():
                file_path = candidate
                break
        if file_path is None:
            raise ValueError("No adata file has been loaded. Please call /read_adata first.")

    abs_path = str(Path(file_path).resolve())
    if not Path(abs_path).exists():
        raise ValueError(f"AnnData file not found at: {abs_path}")

    mtime = os.path.getmtime(abs_path)
    if abs_path in _ADATA_CACHE:
        cached_mtime, cached_adata = _ADATA_CACHE[abs_path]
        if cached_mtime == mtime:
            _ADATA_CACHE[abs_path] = _ADATA_CACHE.pop(abs_path)  # LRU: mark as most recently used
            return cached_adata

    print(f"[CACHE MISS] Reading AnnData into memory from: {abs_path}")
    t0 = time.time()
    try:
        est_bytes = _estimate_adata_bytes(abs_path)
    except Exception:
        est_bytes = 0
    _ADATA_CACHE.pop(abs_path, None)  # stale (mtime changed) entry
    _ADATA_SIZES.pop(abs_path, None)
    _evict_adata_for(est_bytes)
    adata = sc.read_h5ad(abs_path)
    reconstruct_obsm_cols = {
        "ligand_receptor_cosine_similarity": "ligand_receptor",
        "ligand_receptor_p_value": "ligand_receptor",
        "ligand_receptor_category": "ligand_receptor",
        "cell_comp_tf_activity_cosine_similarity": "cell_comp_tf_activity",
        "cell_comp_tf_activity_category": "cell_comp_tf_activity",
    }

    # Label tables (LIANA's "high-high", ... per spot and pair) stored as int8 codes with their labels in
    # uns["obsm_category_labels"] (pipeline, compact_category_obsm.py): labels again, as categoricals,
    # which need a byte per value where the strings needed tens of GB for a large sample
    decoded = set()
    for obsm_key, labels in (adata.uns.get("obsm_category_labels") or {}).items():
        if obsm_key in adata.obsm:
            codes = np.asarray(adata.obsm[obsm_key])
            labels = np.asarray(labels).astype(str)
            adata.obsm[obsm_key] = pd.DataFrame(
                {i: pd.Categorical.from_codes(codes[:, i], categories=labels) for i in range(codes.shape[1])},
                index=adata.obs_names,
            )
            decoded.add(obsm_key)

    for obsm_key, col_names in reconstruct_obsm_cols.items():
        if obsm_key in adata.obsm and 'liana_columns' in adata.uns and col_names in adata.uns["liana_columns"]:
            if obsm_key in decoded:
                adata.obsm[obsm_key].columns = list(adata.uns["liana_columns"][col_names])
                continue
            adata.obsm[obsm_key] = pd.DataFrame(
                adata.obsm[obsm_key],
                columns=adata.uns["liana_columns"][col_names],
                index=adata.obs_names,
            )

    # Evict oldest entry if cache exceeds limit
    if len(_ADATA_CACHE) >= _MAX_ADATA_CACHE_SIZE:
        oldest_key = next(iter(_ADATA_CACHE))
        del _ADATA_CACHE[oldest_key]
        _ADATA_SIZES.pop(oldest_key, None)

    _ADATA_CACHE[abs_path] = (mtime, adata)
    _ADATA_SIZES[abs_path] = est_bytes
    print(f"[CACHE LOADED] AnnData loaded in {time.time() - t0:.2f}s (cached in memory)")
    return adata

GRID_PREFIX = "grid_"

def strip_grid_prefix_dict(d: dict, prefix: str = GRID_PREFIX) -> dict:
    out = {}
    for k, v in d.items():
        if k.startswith(prefix):
            out[k[len(prefix):]] = v
        else:
            out[k] = v
    return out

def prefer_unprefixed_then_grid(adata, key: str, prefix: str = GRID_PREFIX) -> str | None:
    """
    Return the key that exists: prefer key, else prefix+key, else None
    """
    if key in adata.obs.columns:
        return key
    k2 = f"{prefix}{key}"
    if k2 in adata.obs.columns:
        return k2
    return None


def _sanitize_filename(name: str) -> str:
    """
    Make a filename safe by allowing only alphanumeric characters and . _ -.
    Everything else is replaced with an underscore.
    """
    return "".join(c if c.isalnum() or c in "._-" else "_" for c in name)


def _normalize_gene_key(gene: str) -> str:
    return gene.strip().lower()


def _gene_http_error(err: "GeneLookupError") -> HTTPException:  # quoted: GeneLookupError is imported further down
    """404 for an unknown gene, 409 when casing alone leaves several candidates. The detail stays
    a plain string (what these routes always returned); the stable code is in the X-Error-Code header."""
    status = 409 if err.code in ("gene_ambiguous", "column_ambiguous") else 404
    return HTTPException(status_code=status, detail=err.message, headers={"X-Error-Code": err.code})


def _gene_match_headers(match: "GeneMatch") -> Dict[str, str]:
    """Which gene a lookup landed on, for routes whose JSON body is a bare {barcode: value} map.
    Percent-encoded because header values must be latin-1."""
    return {
        "X-Gene-Canonical": quote(match.canonical, safe=""),
        "X-Gene-Var-Name": quote(match.var_name, safe=""),
        "X-Gene-Matched-By": match.matched_by,
    }


def _resolve_gene_match(adata: sc.AnnData, gene: str, adata_path: Optional[str] = None) -> "GeneMatch":
    """Shared gene lookup (see gene_lookup.py): exact var_name, unique case-insensitive var_name,
    unique case-insensitive var['symbol'], then Ensembl id. Raises GeneLookupError."""
    ensembl_map = (lambda: _get_gene_symbol_map(adata_path)) if adata_path else None
    match, _ = resolve_gene(adata, gene, ensembl_map)
    return match


def _resolve_gene_name(
    adata: sc.AnnData, gene: str, adata_path: Optional[str] = None
) -> Optional[str]:
    """
    Resolve `gene` to the actual var_names entry (so callers can index with it directly), or
    None if no gene matches. Ensembl ids are accepted as well as symbols: SPONGE identifies genes
    by Ensembl id everywhere, so a gene picked out of a SPONGE module arrives as `ENSG00000141510`
    while `var_names` holds `TP53`. An ambiguous name raises GeneLookupError.

    `adata_path` is only the cache key for the symbol map; callers should pass the path they
    already resolved.
    """
    try:
        return _resolve_gene_match(adata, gene, adata_path).var_name
    except GeneLookupError as err:
        if err.code == "gene_not_found":
            return None
        raise


# -----------------------------------------------------------------------------
# Ensembl id -> gene symbol
#
# SPONGE is the reason this exists: its networks, its ceRNA modules and therefore every
# score derived from them (`uns["sponge_genesets"]`, the `*_sponge` obsm tables, the
# interaction/analysis CSVs) are keyed by Ensembl gene id, while GENIE3 and the expression
# matrix are keyed by symbol. Without a translation layer the whole SPONGE half of the UI
# reads as `ENSG00000141510` where the GENIE3 half reads `TP53`.
#
# The mapping is derived from the dataset's own `var` rather than an external annotation
# release, so an id always resolves to the symbol *this* dataset uses for it — the two can
# genuinely disagree across Ensembl releases, and a label that contradicts the gene-expression
# view would be worse than no label at all.
# -----------------------------------------------------------------------------

# The Ensembl-id / symbol helpers (_ENSEMBL_ID_RE, build_gene_symbol_map, ...) live in gene_lookup.py
# so the correlation engine resolves genes exactly as /X/{gene} does.
from gene_lookup import (  # noqa: E402
    GeneLookupError,
    GeneMatch,
    build_gene_symbol_map as _build_gene_symbol_map,
    resolve_column,
    resolve_gene,
)

# path -> (mtime, {ensembl_id: symbol}). Keyed the same way as _ADATA_CACHE so a re-written
# h5ad invalidates the map with it.
_GENE_SYMBOL_CACHE: Dict[str, tuple] = {}




def _get_gene_symbol_map(adata_path: str) -> Dict[str, str]:
    """Cached _build_gene_symbol_map for the dataset at `adata_path`."""
    abs_path = str(Path(adata_path).resolve())
    mtime = os.path.getmtime(abs_path) if Path(abs_path).exists() else None

    cached = _GENE_SYMBOL_CACHE.get(abs_path)
    if cached is not None and cached[0] == mtime:
        return cached[1]

    mapping = _build_gene_symbol_map(_load_adata_cached(adata_path))
    _GENE_SYMBOL_CACHE[abs_path] = (mtime, mapping)
    return mapping


def _get_visible_dataset_paths(session_data: SessionData) -> Dict[str, str]:
    """
    Return dataset_id -> adata_path for datasets visible to this user.
    Visibility:
      - builtin datasets (always)
      - uploaded datasets owned by user or marked shared (__shared__)
    """
    visible: Dict[str, str] = {}
    all_datasets = dataset_registry.get_all_datasets(as_dict=True)

    for dataset_id, dataset_dict in all_datasets.get("builtin", {}).items():
        adata_path = dataset_dict.get("adata_path")
        if adata_path and Path(adata_path).exists():
            visible[dataset_id] = adata_path

    username = session_data.username
    for dataset_id, dataset_dict in all_datasets.get("uploaded", {}).items():
        owner = dataset_dict.get("user")
        if owner not in {username, "__shared__"}:
            continue
        adata_path = dataset_dict.get("adata_path")
        if adata_path and Path(adata_path).exists():
            visible[dataset_id] = adata_path

    return visible


def _resolve_adata_path(session_data: SessionData, dataset_id: Optional[str] = None) -> str:
    """
    Resolve adata path with type-aware selection for main/compare view isolation.

    Resolution order:
    1) If explicit dataset_id param provided: use that dataset (main/compare separated)
    2) If session has current_dataset_id: use that (implicit fallback)
    3) Return session_data.adata_path (legacy fallback)
    4) Builtin fallback handled in _load_adata_cached when None

    Type-aware path selection ensures correct file for analysis type:
    - XeniumDataset: prefer tangram results, then grid adata, then adata_path
    - MultiomeDataset: prefer adata_st_scores_path (ST with scores), then adata_tg_scores_path
    - VisiumDataset: prefer tangram results if available, else adata_path

    This ensures main and compare views with different datasets don't cross-contaminate.
    """
    # Determine which dataset_id to use (explicit param always wins)
    source = None
    effective_dataset_id = None

    if dataset_id:
        # Explicit parameter - this is the authoritative source
        effective_dataset_id = dataset_id
        source = "explicit_param"
    elif session_data.current_dataset_id:
        # Implicit fallback from session state
        effective_dataset_id = session_data.current_dataset_id
        source = "session_state"

    if effective_dataset_id:
        try:
            # Resolve and authorize dataset for current user
            dataset_dict = _resolve_dataset_dict(session_data, effective_dataset_id)

            # Determine dataset type and return appropriate path
            dataset_type = dataset_dict.get("type", "Visium")

            if dataset_type == "Xenium":
                # For Xenium: prefer tangram results, then grid adata, then fallback
                if dataset_dict.get("tangram_adata_path"):
                    selected_path = dataset_dict["tangram_adata_path"]
                    path_type = "tangram_adata_path"
                elif dataset_dict.get("xenium_grid_adata_path"):
                    selected_path = dataset_dict["xenium_grid_adata_path"]
                    path_type = "xenium_grid_adata_path"
                else:
                    selected_path = dataset_dict.get("adata_path")
                    path_type = "adata_path"
                return selected_path

            elif dataset_type == "multiome":
                # For multiome: prefer ST scores (best for viewing), then tangram projected
                if dataset_dict.get("adata_st_scores_path"):
                    selected_path = dataset_dict["adata_st_scores_path"]
                    path_type = "adata_st_scores_path"
                elif dataset_dict.get("adata_tg_scores_path"):
                    selected_path = dataset_dict["adata_tg_scores_path"]
                    path_type = "adata_tg_scores_path"
                elif dataset_dict.get("tangram_adata_path"):
                    selected_path = dataset_dict["tangram_adata_path"]
                    path_type = "tangram_adata_path"
                else:
                    selected_path = dataset_dict.get("adata_path")
                    path_type = "adata_path"
                return selected_path

            else:
                # VisiumDataset and default: prefer tangram results if available
                if dataset_dict.get("tangram_adata_path"):
                    selected_path = dataset_dict["tangram_adata_path"]
                    path_type = "tangram_adata_path"
                else:
                    selected_path = dataset_dict.get("adata_path")
                    path_type = "adata_path"
                return selected_path

        except HTTPException:
            # Re-raise HTTP exceptions (auth errors, not found, etc.)
            raise
        except Exception as e:
            print(f"[RESOLVE ERROR] Failed to resolve dataset {effective_dataset_id}: {e}")
            raise HTTPException(status_code=500, detail=f"Failed to resolve dataset: {str(e)}")

    # Fallback to session state adata_path
    print(f"[RESOLVE] fallback → session.adata_path")
    return session_data.adata_path


def _resolve_dataset_dict(session_data: SessionData, dataset_id: str) -> Dict[str, Any]:
    """Resolve and authorize a dataset record by id for current user."""
    all_datasets = dataset_registry.get_all_datasets(as_dict=True)

    builtin = all_datasets.get("builtin", {}).get(dataset_id)
    if builtin:
        return builtin

    uploaded = all_datasets.get("uploaded", {}).get(dataset_id)
    if not uploaded:
        raise HTTPException(status_code=404, detail=f"Dataset '{dataset_id}' not found")

    owner = uploaded.get("user")
    if owner not in {session_data.username, "__shared__"}:
        raise HTTPException(status_code=403, detail=f"Dataset '{dataset_id}' is not visible")

    return uploaded


def _resolve_network_path(
    session_data: SessionData,
    dataset_id: Optional[str],
    network_key: str,
    fallback_session_path: Optional[str],
) -> Optional[str]:
    """Resolve dataset-specific network path, falling back to session path."""
    if dataset_id:
        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        return dataset_dict.get(network_key)
    return fallback_session_path


def _extract_gene_min_max(
    adata: sc.AnnData, gene: str, adata_path: Optional[str] = None
) -> Optional[Dict[str, float]]:
    """
    Return min/max for one gene from an AnnData object.
    Returns None if gene is not found.

    `adata_path` is passed straight through to _resolve_gene_name as its symbol-map cache key.
    """
    try:
        match = _resolve_gene_match(adata, gene, adata_path)
    except GeneLookupError as err:
        if err.code != "gene_not_found":
            print(f"[X_stats] {err.message}")
        return None
    resolved_gene = match.var_name

    vector = adata[:, resolved_gene].X
    if sparse.issparse(vector):
        min_val = float(vector.min())
        max_val = float(vector.max())
    else:
        arr = np.asarray(vector).ravel()
        if arr.size == 0:
            return None
        min_val = float(np.min(arr))
        max_val = float(np.max(arr))

    return {"min": min_val, "max": max_val, "gene": match.canonical}


def _get_cached_or_compute_gene_stats(dataset_id: str, adata_path: str, gene: str) -> Optional[Dict[str, float]]:
    """
    Return min/max for (dataset, gene), using TTL cache.
    """
    now = datetime.utcnow()
    cache_key = (dataset_id, _normalize_gene_key(gene))
    cached = GENE_STATS_CACHE.get(cache_key)
    if cached and cached.get("expires_at") and cached["expires_at"] > now:
        return {"min": float(cached["min"]), "max": float(cached["max"]), "gene": cached.get("gene")}

    adata = _load_adata_cached(adata_path)
    stats = _extract_gene_min_max(adata, gene, adata_path)
    if stats is None:
        return None

    GENE_STATS_CACHE[cache_key] = {
        "min": stats["min"],
        "max": stats["max"],
        "gene": stats.get("gene"),
        "expires_at": now + timedelta(seconds=GENE_STATS_CACHE_TTL_SECONDS),
    }
    return stats


def _ensure_under_max_size(upload: UploadFile) -> None:
    """
    If MAX_FILE_MB is set, check the upload size and raise HTTP 413 if exceeded.
    Note: This reads the in-memory/temporary file; cost is proportional to file size.
    """
    if MAX_FILE_MB is None:
        return
    # Remember current cursor position, go to end to measure, then restore.
    stream = upload.file
    pos = stream.tell()
    stream.seek(0, 2)  # seek to end
    size_bytes = stream.tell()
    stream.seek(pos, 0)  # restore
    size_mb = size_bytes / (1024 * 1024)
    print(f"MAX_FILE_MB: {MAX_FILE_MB}, size_mb: {size_mb}")
    if size_mb > MAX_FILE_MB:
        raise HTTPException(
            status_code=413,
            detail=f"File '{upload.filename}' exceeds size limit of {MAX_FILE_MB} MB (got ~{size_mb:.1f} MB).",
        )


def save_file(upload: Optional[UploadFile], job_dir: Path) -> Optional[str]:
    """
    Persist an uploaded file inside the given job directory.
    Returns the absolute path as string, or None if no file was provided.

    - Ensures the job directory exists.
    - Sanitizes the original filename.
    - Writes the file stream to disk (binary mode).
    """
    if not upload:
        return None

    print(f"Saving uploaded file: {upload.filename}")
    _ensure_under_max_size(upload)
    print(f"ensured under max size: {upload.filename}")

    job_dir.mkdir(parents=True, exist_ok=True)
    safe_name = _sanitize_filename(upload.filename or "upload.bin")
    dest = job_dir / safe_name

    with dest.open("wb") as f:
        shutil.copyfileobj(upload.file, f)

    # Return as string for JSON serialization
    return str(dest.resolve())



def _step_and_borders_networks(edge_annotations: np.ndarray) -> dict[str, Any]:
    """
    Given an array of edge annotations, compute an appropriate step size and borders
    for binning the annotations into categories.
    """
    if edge_annotations is None or len(edge_annotations) == 0:
        return {"step": 0.1, "min_border": 0.0, "max_border": 1.0, "default_value": 0.5}

    w_min = float(np.min(edge_annotations))
    w_max = float(np.max(edge_annotations))
    w_range = w_max - w_min

    if w_range == 0:
        return {
            "step": 1.0,
            "min_border": w_min - 0.5,
            "max_border": w_max + 0.5,
            "default_value": w_min,
        }

    # Determine step size based on range
    if w_range <= 0.1:
        step = 0.01
    elif w_range <= 1.0:
        step = 0.1
    elif w_range <= 10.0:
        step = 1.0
    else:
        step = 10.0

    num_possible_steps = w_range / step

    # Calculate borders
    min_border = float(np.floor(w_min / step) * step)
    max_border = float(np.ceil(w_max / step) * step)

    default_value = float(min_border + (np.ceil(num_possible_steps / 2) * step))

    return {"step": step, "min_border": min_border, "max_border": max_border, "default_value": default_value}



def get_subnetwork_data(file_path, gene_set, network_type):
    # gene_set is a set or list of gene names
    if not file_path or not os.path.exists(file_path):
        return pd.DataFrame(), {}

    # Expand gene set to handle case variations (e.g. ATF6 vs Atf6 for mouse datasets)
    raw_genes = [str(g) for g in gene_set if g is not None]
    expanded_gene_set = (
        set(raw_genes)
        | {g.lower() for g in raw_genes}
        | {g.upper() for g in raw_genes}
        | {g.capitalize() for g in raw_genes}
        | {g.title() for g in raw_genes}
    )

    filtered_rows = []
    edge_annotations = []
    if str(file_path).endswith(".parquet"):
        # Parquet network: read only the rows that touch the gene set (predicate pushdown on the gene columns)
        gene_cols = _SWARM_EDGE_COLUMNS.get(network_type)
        if gene_cols is None:
            return pd.DataFrame(), {}
        genes = sorted(expanded_gene_set)
        chunks = [pd.read_parquet(file_path, filters=[[(gene_cols[0], "in", genes)], [(gene_cols[1], "in", genes)]])]
    else:
        chunks = pd.read_csv(file_path, chunksize=10000)
    for chunk in chunks:
        if network_type == "genie":
            mask = chunk["regulatoryGene"].astype(str).isin(expanded_gene_set) | chunk[
                "targetGene"
            ].astype(str).isin(expanded_gene_set)
            annotation = "weight"
        elif network_type == "sponge":
            gene_mask = chunk["geneA"].astype(str).isin(expanded_gene_set) | chunk["geneB"].astype(str).isin(expanded_gene_set)

            mask = (
                gene_mask
                & chunk["p.adj"].notna()
                & chunk["p.adj"].lt(0.05)
                & chunk["mscor"].notna()
                & chunk["mscor"].abs().gt(0.1)
            )
            annotation = "p.adj"
        else:
            continue
        filtered_chunk = chunk[mask]
        if not filtered_chunk.empty:
            edge_annotations.extend(filtered_chunk[annotation].dropna().values.tolist())
            filtered_rows.append(filtered_chunk)
            del filtered_chunk, chunk

    if filtered_rows:
        return pd.concat(filtered_rows, ignore_index=True), _step_and_borders_networks(np.array(edge_annotations))
    else:
        return pd.DataFrame(), {}


# -----------------------------------------------------------------------------
# swarm_nextflow result folders
#
# Datasets registered from a swarm_nextflow config carry metadata["swarm"]:
#   keys.obsm            tool obsm name -> pipeline obsm name (only where they differ)
#   keys.autocorrelation tool table name -> {"moranI": uns key, "gearyC": uns key}
#   paths                genie/sponge subnets (Parquet, each edge once; older results: JSON
#                        {module: [edge records]}) and modules JSON ({regulator: [targets]})
# Every lookup falls back to the tool's own names, so other datasets are unaffected.
# -----------------------------------------------------------------------------

_SWARM_JSON_CACHE: Dict[str, Any] = {}
_SWARM_PARQUET_CACHE: Dict[str, Any] = {}

# Most edges the GENIE3 graph draws: the "Minimum Edges in Graph" slider ends at 50
# (regulatory-scores-panel.component.html). Keep in sync when that slider changes.
SWARM_MAX_GRAPH_EDGES = 50

# Gene columns of the subnets table (create_subnetworks.py keeps the input network's column names)
_SWARM_EDGE_COLUMNS = {"genie": ("regulatoryGene", "targetGene"), "sponge": ("geneA", "geneB")}


def _swarm_info(session_data: "SessionData", dataset_id: Optional[str]) -> Dict[str, Any]:
    effective_id = dataset_id or session_data.current_dataset_id
    if not effective_id:
        return {}
    try:
        dataset_dict = _resolve_dataset_dict(session_data, effective_id)
    except HTTPException:
        return {}
    return (dataset_dict.get("metadata") or {}).get("swarm") or {}


def _load_json_cached(path: str) -> Any:
    mtime = os.path.getmtime(path)
    cached = _SWARM_JSON_CACHE.get(path)
    if cached and cached[0] == mtime:
        return cached[1]
    with open(path) as f:
        payload = json.load(f)
    _SWARM_JSON_CACHE[path] = (mtime, payload)
    return payload


def _swarm_obsm_table(info: Dict[str, Any], table: str, adata: sc.AnnData) -> str:
    """Map a tool obsm name to the pipeline's obsm key when the tool name is missing."""
    if table in adata.obsm:
        return table
    mapped = info.get("keys", {}).get("obsm", {}).get(table)
    return mapped if mapped and mapped in adata.obsm else table


def _load_subnets_parquet_cached(path: str, network: str):
    """Subnets table with categorical gene columns, and the upper-cased categories for module lookups."""
    mtime = os.path.getmtime(path)
    cached = _SWARM_PARQUET_CACHE.get(path)
    if cached and cached[0] == mtime:
        return cached[1], cached[2], cached[3]
    edges = pd.read_parquet(path)
    gene_cols = _SWARM_EDGE_COLUMNS[network]
    if not all(col in edges.columns for col in gene_cols):
        gene_cols = tuple(edges.columns[:2])
    upper_categories = {}
    for col in gene_cols:
        # Categorical: the genes are stored once, and a module lookup compares only the distinct names
        edges[col] = edges[col].astype(str).astype("category")
        upper_categories[col] = np.asarray(edges[col].cat.categories.str.upper())
    _SWARM_PARQUET_CACHE[path] = (mtime, edges, gene_cols, upper_categories)
    return edges, gene_cols, upper_categories


def _genes_mask(edges: pd.DataFrame, col: str, upper_categories: np.ndarray, genes_upper: set) -> np.ndarray:
    """Rows whose gene in `col` is one of `genes_upper` (case-insensitive, via the category codes)."""
    hit = np.isin(upper_categories, list(genes_upper))
    codes = edges[col].cat.codes.to_numpy()
    return (codes >= 0) & hit[np.clip(codes, 0, None)] if len(hit) else np.zeros(len(edges), dtype=bool)


def _graph_edges(module_edges: pd.DataFrame, gene_cols, upper_categories, regulator: str, weight: str = "weight") -> pd.DataFrame:
    """
    The module edges the GENIE3 graph can show at any slider position (visualizeGenie3Subgraph): the frontend
    keeps the edges above the weight cutoff, takes the N strongest (N <= SWARM_MAX_GRAPH_EDGES), uses their
    genes plus the regulator as nodes and draws every edge above the cutoff between those nodes. The N strongest
    edges above any cutoff are always among the strongest SWARM_MAX_GRAPH_EDGES overall (ties included), so these
    plus all edges between their genes give the same graph as the full module, in the original edge order.
    """
    weights = module_edges[weight].to_numpy(dtype=float)
    valid = weights[~np.isnan(weights)]
    if len(valid) <= SWARM_MAX_GRAPH_EDGES:
        return module_edges
    threshold = np.partition(valid, len(valid) - SWARM_MAX_GRAPH_EDGES)[len(valid) - SWARM_MAX_GRAPH_EDGES]
    top = module_edges[weights >= threshold]
    nodes = {str(g).upper() for col in gene_cols for g in top[col]} | {regulator.upper()}
    keep = np.ones(len(module_edges), dtype=bool)
    for col in gene_cols:
        keep &= _genes_mask(module_edges, col, upper_categories[col], nodes)
    return module_edges[keep]


def _swarm_connections_parquet(info: Dict[str, Any], network: str, path: str, gene_set_name: str) -> Dict[str, Any]:
    """Select one module's edges from the subnets table: edges touching the module's regulator or targets."""
    genesets_path = (info.get("paths") or {}).get(f"{network}_genesets_path")
    genesets = _load_json_cached(genesets_path) if genesets_path and os.path.exists(genesets_path) else {}
    key = gene_set_name if gene_set_name in genesets else next(
        (k for k in genesets if str(k).lower() == gene_set_name.lower()), None
    )
    if key is None:
        return {"connections": [], "slider_data": {}}
    targets = genesets[key] if isinstance(genesets[key], list) else [genesets[key]]
    # Same rule as create_subnetworks.py: genes matched case-insensitively
    genes_upper = {str(g).upper() for g in list(targets) + [key]}

    edges, gene_cols, upper_categories = _load_subnets_parquet_cached(path, network)
    mask = np.zeros(len(edges), dtype=bool)
    for col in gene_cols:
        mask |= _genes_mask(edges, col, upper_categories[col], genes_upper)
    module_edges = edges[mask]

    annotation = "weight" if network == "genie" else "p.adj"
    values = module_edges[annotation].to_numpy(dtype=float) if annotation in module_edges else np.array([])
    values = values[~np.isnan(values)]
    slider_data = _step_and_borders_networks(values) if len(values) else {}
    if network == "genie" and "weight" in module_edges:
        module_edges = _graph_edges(module_edges, gene_cols, upper_categories, str(key))
    # NaN is not valid JSON: send it as null
    records = module_edges.astype(object).where(module_edges.notna(), None).to_dict(orient="records")
    return {"connections": records, "slider_data": slider_data, "gene_set_name": str(key)}


def _swarm_connections(info: Dict[str, Any], network: str, gene_set_name: str) -> Optional[Dict[str, Any]]:
    """Module subnetwork precomputed by the pipeline (create_subnetworks.py), or None if not available."""
    path = (info.get("paths") or {}).get(f"{network}_subnets_path")
    if not path or not os.path.exists(path):
        return None
    if path.endswith(".parquet"):
        return _swarm_connections_parquet(info, network, path, gene_set_name)
    subnets = _load_json_cached(path)
    key = gene_set_name if gene_set_name in subnets else next(
        (k for k in subnets if str(k).lower() == gene_set_name.lower()), None
    )
    edges = subnets.get(key, []) if key is not None else []
    annotation = "weight" if network == "genie" else "p.adj"
    values = np.array([e[annotation] for e in edges if e.get(annotation) is not None], dtype=float)
    return {
        "connections": edges,
        "slider_data": _step_and_borders_networks(values) if len(values) else {},
        "gene_set_name": str(key) if key is not None else gene_set_name,
    }


# -----------------------------------------------------------------------------
# Convenience endpoints
# -----------------------------------------------------------------------------

async def cleanup_expired_sessions():
     while True:
        try:
            await asyncio.sleep(300)  # Check every 5 minutes
            current_time = datetime.now()
            expired_sessions = []

            # InMemoryBackend doesn't expose _data directly, so we skip aggressive cleanup.
            # Sessions will naturally be garbage collected when no longer referenced.
            # This is a fallback that won't error out.
            pass
        except Exception as e:
            print(f"Error in cleanup task: {e}")



@app.post("/reset_session")
async def reset_session(session_id: UUID = Depends(cookie)):
    """Call this on page reload to clear old data"""
    session_data = await _read_or_restore_session(session_id)
    # Reset all data except username
    session_data.adata_path = None
    session_data.genie_network_path = None
    session_data.sponge_network_path = None
    session_data.current_dataset_id = None
    session_data.created_at = datetime.now()  # Reset timestamp
    await backend.update(session_id, session_data)
    return {"status": "session reset"}


# Simple health check used by load balancers, monitors, or quick manual checks.
@app.get("/health")
def health():
    return {"ok": True}


# Redirect the root URL to the interactive API docs (Swagger UI).
@app.get("/", include_in_schema=False)
def root():
    return RedirectResponse(url="/docs")


# Small JSON index describing key endpoints (for human orientation).
@app.get("/api", include_in_schema=False)
def api_root():
    return {
        "ok": True,
        "message": "API ready",
        "endpoints": {
            "POST /api/upload": "Upload form-data",
            "GET /health": "Health check",
            "GET /docs": "Interactive documentation (Swagger UI)",
        },
    }


# -----------------------------------------------------------------------------
# Upload endpoint
# -----------------------------------------------------------------------------
@app.middleware("http")
async def log_requests(request: Request, call_next):
    print(f"[REQ] {request.method} {request.url} content-length={request.headers.get('content-length')}")
    return await call_next(request)

def build_upload_request(
    email: Optional[str],
    dataset: str,
    saved_files: Dict[str, Optional[str]],
    # Spatial
    spatial_normalization: bool,
    spatial_filtering: bool,
    # Tangram
    use_tangram: bool,
    singlecell_filtering: bool,
    singlecell_normalization: bool,
    gene_selection_mode: Optional[List[str]],
    gene_list_column: Optional[str],
    # Multiome
    use_multiome: bool,
    # Scores
    score_network: bool,
    score_squidpy: bool,
    score_liana_plus: bool,
    score_chromVar: bool,
    score_differential_motif_activity: bool,
    score_motif_enrichment: bool,
    score_FootprintingBias: bool,
    genome: Optional[str],
    # Network Algos
    alg_viper: bool,
    alg_aucell: bool,
    alg_gsva: bool,
    alg_ssgsea: bool,
    # SPONGE-Params
    net_m_score_threshold: Optional[float],
    net_p_adjust: Optional[str],
    net_ensembl_id_col: Optional[str],
    net_feature_col: Optional[str],
    net_rna_types: Optional[str],
    net_max_modules: Optional[int],
    # GENIE3-Params
    genie3_top_n_weights: Optional[int],
    genie3_n_regulatory_genes: Optional[int],
    genie3_n_regulons: Optional[int],
    # Squidpy Flags + Params
    squidpy_moranI: bool,
    squidpy_moranI_n_perms: Optional[int],
    squidpy_moranI_two_tailed: bool,
    squidpy_moranI_corr_method: Optional[str],
    squidpy_gearyC: bool,
    squidpy_gearyC_n_perms: Optional[int],
    squidpy_gearyC_two_tailed: bool,
    squidpy_gearyC_corr_method: Optional[str],
    squidpy_centrality_score: bool,
    squidpy_centrality_score_cluster_key: Optional[str],
    squidpy_co_occurrence: bool,
    squidpy_co_occurrence_cluster_key: Optional[str],
    squidpy_co_occurrence_interval: Optional[int],
    squidpy_co_occurrence_n_splits: Optional[int],
    squidpy_neighborhood_enrichment: bool,
    squidpy_neighborhood_enrichment_cluster_key: Optional[str],
    squidpy_neighborhood_enrichment_library_key: Optional[str],
    squidpy_neighborhood_enrichment_n_perms: Optional[int],
    # ChromVAR Flags + Params
    chromVar_moranI: bool,
    chromVar_moranI_n_perms: Optional[int],
    chromVar_moranI_two_tailed: Optional[str],
    chromVar_moranI_corr_method: Optional[str],
    chromVar_gearyC: bool,
    chromVar_gearyC_n_perms: Optional[int],
    chromVar_gearyC_two_tailed: Optional[str],
    chromVar_gearyC_corr_method: Optional[str],
    chromVar_differential_motif_activity: bool,
    # LIANA
    liana_composition_column: Optional[str],
) -> UploadRequest:
    """
    Convert individual form parameters into a structured UploadRequest model.
    """
    from models import (
        FilesInput,
        SpatialInput,
        TangramInput,
        MultiomeInput,
        ScoresInput,
        NetworkAlgorithms,
        SpongeParams,
        Genie3Params,
        NetworkConfig,
        SquidpyMoranIParams,
        SquidpyGearyCParams,
        SquidpyCentralityParams,
        SquidpyCoOccurrenceParams,
        SquidpyNeighborhoodEnrichmentParams,
        SquidpyConfig,
        ChromVarMoranIParams,
        ChromVarGearyCParams,
        ChromVarConfig,
        LianaConfig,
        UploadRequest,
    )

    files_input = FilesInput(**saved_files)

    spatial_input = SpatialInput(
        normalization=spatial_normalization,
        filtering=spatial_filtering,
    )

    tangram_like_use = use_tangram or use_multiome

    tangram_input = TangramInput(
        use=tangram_like_use,
        filtering=singlecell_filtering if tangram_like_use else None,
        normalization=singlecell_normalization if tangram_like_use else None,
        gene_selection_mode=gene_selection_mode if (tangram_like_use and gene_selection_mode) else None,
        gene_list_column=gene_list_column if (tangram_like_use and gene_list_column) else None,
    )

    multiome_input = MultiomeInput(use=use_multiome)

    scores_input = ScoresInput(
        network=score_network,
        squidpy=score_squidpy,
        liana_plus=score_liana_plus,
        chromVar=score_chromVar,
        differential_motif_activity=score_differential_motif_activity,
        motif_enrichment=score_motif_enrichment,
        footprinting=score_FootprintingBias,
    )

    network_config = NetworkConfig(
        algorithms=NetworkAlgorithms(
            viper=alg_viper,
            aucell=alg_aucell,
            gsva=alg_gsva,
            ssgsea=alg_ssgsea,
        ),
        sponge_params=SpongeParams(
            m_score_threshold=net_m_score_threshold,
            p_adjust=net_p_adjust,
            ensembl_id_col=net_ensembl_id_col,
            feature_col=net_feature_col,
            rna_types=net_rna_types,
            max_modules=net_max_modules,
        ),
        genie3_params=Genie3Params(
            top_n_weights=genie3_top_n_weights,
            n_regulatory_genes=genie3_n_regulatory_genes,
            n_regulons=genie3_n_regulons,
        ),
    )

    squidpy_config = SquidpyConfig(
        moranI=squidpy_moranI,
        moranI_params=SquidpyMoranIParams(
            n_perms=squidpy_moranI_n_perms,
            two_tailed=squidpy_moranI_two_tailed,
            corr_method=squidpy_moranI_corr_method,
        ),
        gearyC=squidpy_gearyC,
        gearyC_params=SquidpyGearyCParams(
            n_perms=squidpy_gearyC_n_perms,
            two_tailed=squidpy_gearyC_two_tailed,
            corr_method=squidpy_gearyC_corr_method,
        ),
        centrality_score=squidpy_centrality_score,
        centrality_score_params=SquidpyCentralityParams(
            cluster_key=squidpy_centrality_score_cluster_key,
        ),
        co_occurrence=squidpy_co_occurrence,
        co_occurrence_params=SquidpyCoOccurrenceParams(
            cluster_key=squidpy_co_occurrence_cluster_key,
            interval=squidpy_co_occurrence_interval,
            n_splits=squidpy_co_occurrence_n_splits,
        ),
        neighborhood_enrichment=squidpy_neighborhood_enrichment,
        neighborhood_enrichment_params=SquidpyNeighborhoodEnrichmentParams(
            cluster_key=squidpy_neighborhood_enrichment_cluster_key,
            library_key=squidpy_neighborhood_enrichment_library_key,
            n_perms=squidpy_neighborhood_enrichment_n_perms,
        ),
    )

    chromvar_config = ChromVarConfig(
        moranI=chromVar_moranI,
        moranI_params=ChromVarMoranIParams(
            n_perms=chromVar_moranI_n_perms,
            two_tailed=chromVar_moranI_two_tailed,
            corr_method=chromVar_moranI_corr_method,
        ),
        gearyC=chromVar_gearyC,
        gearyC_params=ChromVarGearyCParams(
            n_perms=chromVar_gearyC_n_perms,
            two_tailed=chromVar_gearyC_two_tailed,
            corr_method=chromVar_gearyC_corr_method,
        ),
        differential_motif_activity=chromVar_differential_motif_activity,
    )

    liana_config = LianaConfig(
        composition_column=liana_composition_column,
    )

    return UploadRequest(
        email=email,
        dataset=DatasetType(dataset),
        files=files_input,
        spatial=spatial_input,
        tangram=tangram_input,
        multiome=multiome_input,
        scores=scores_input,
        network=network_config,
        squidpy=squidpy_config,
        chromVar=chromvar_config,
        liana=liana_config,
        genome=genome,
    )


# Main endpoint for receiving form fields and files (multipart/form-data).
# It creates a dedicated job directory, saves all provided files there,
# stores a config JSON for reproducibility, and returns a summary payload.

@app.post("/api/upload", dependencies=[Depends(cookie)])
async def upload(
    # --- metadata ---
    email: Optional[str] = Form(None),
    dataset: str = Form(...),
    # --- files ---
    spatial_h5ad: UploadFile = File(...),
    single_cell_h5ad: Optional[UploadFile] = File(None),
    gene_list_file: Optional[UploadFile] = File(None),
    multiome_rds: Optional[UploadFile] = File(None),
    fragments_tsv_gz: Optional[UploadFile] = File(None),
    fragments_tsv_gz_tbi: Optional[UploadFile] = File(None),
    genie3_network: Optional[UploadFile] = File(None),
    sponge_networkanalysis: Optional[UploadFile] = File(None),
    sponge_networkinteractions: Optional[UploadFile] = File(None),
    liana_genie3_network: Optional[UploadFile] = File(None),
    liana_pathway_network: Optional[UploadFile] = File(None),
    # --- spatial options ---
    spatial_normalization: bool = Form(False),
    spatial_filtering: bool = Form(False),
    # --- tangram options ---
    use_tangram: bool = Form(False),
    singlecell_filtering: bool = Form(False),
    singlecell_normalization: bool = Form(False),
    gene_list_column: Optional[str] = Form(None),
    gene_selection_mode: Optional[List[str]] = Form(None),
    # --- multiome options ---
    use_multiome: bool = Form(False),
    # --- scoring ---
    score_network: bool = Form(False),
    score_squidpy: bool = Form(False),
    score_liana_plus: bool = Form(False),
    score_chromVar: bool = Form(False),
    score_differential_motif_activity: bool = Form(False),
    score_motif_enrichment: bool = Form(False),
    score_FootprintingBias: bool = Form(False),
    genome: Optional[str] = Form(None),
    # --- network algorithms ---
    alg_viper: bool = Form(False),
    alg_aucell: bool = Form(False),
    alg_gsva: bool = Form(False),
    alg_ssgsea: bool = Form(False),
    # --- sponge params ---
    net_m_score_threshold: Optional[float] = Form(None),
    net_p_adjust: Optional[str] = Form(None),
    net_ensembl_id_col: Optional[str] = Form(None),
    net_feature_col: Optional[str] = Form(None),
    net_rna_types: Optional[str] = Form(None),
    net_max_modules: Optional[int] = Form(None),
    # --- genie3 params ---
    genie3_top_n_weights: Optional[int] = Form(None),
    genie3_n_regulatory_genes: Optional[int] = Form(None),
    genie3_n_regulons: Optional[int] = Form(None),
    # --- squidpy params ---
    squidpy_moranI: bool = Form(False),
    squidpy_moranI_n_perms: Optional[int] = Form(None),
    squidpy_moranI_two_tailed: bool = Form(False),
    squidpy_moranI_corr_method: Optional[str] = Form(None),
    squidpy_gearyC: bool = Form(False),
    squidpy_gearyC_n_perms: Optional[int] = Form(None),
    squidpy_gearyC_two_tailed: bool = Form(False),
    squidpy_gearyC_corr_method: Optional[str] = Form(None),
    squidpy_centrality_score: bool = Form(False),
    squidpy_centrality_score_cluster_key: Optional[str] = Form(None),
    squidpy_co_occurrence: bool = Form(False),
    squidpy_co_occurrence_cluster_key: Optional[str] = Form(None),
    squidpy_co_occurrence_interval: Optional[int] = Form(None),
    squidpy_co_occurrence_n_splits: Optional[int] = Form(None),
    squidpy_neighborhood_enrichment: bool = Form(False),
    squidpy_neighborhood_enrichment_cluster_key: Optional[str] = Form(None),
    squidpy_neighborhood_enrichment_library_key: Optional[str] = Form(None),
    squidpy_neighborhood_enrichment_n_perms: Optional[int] = Form(None),
    # --- chromvar params ---
    chromVar_moranI: bool = Form(False),
    chromVar_moranI_n_perms: Optional[int] = Form(None),
    chromVar_moranI_two_tailed: Optional[str] = Form(None),
    chromVar_moranI_corr_method: Optional[str] = Form(None),
    chromVar_gearyC: bool = Form(False),
    chromVar_gearyC_n_perms: Optional[int] = Form(None),
    chromVar_gearyC_two_tailed: Optional[str] = Form(None),
    chromVar_gearyC_corr_method: Optional[str] = Form(None),
    chromVar_differential_motif_activity: bool = Form(False),
    # --- liana params ---
    liana_composition_column: Optional[str] = Form(None),
    # --- session ---
    session_data: "SessionData" = Depends(verifier),
):
    """
    Main upload endpoint. Accepts multipart form data with files and options.
    Returns a structured response with processed data paths and configuration.
    """
    print("=== Upload endpoint called ===")
    raw_username = session_data.username
    user_safe = _sanitize_filename(raw_username) or "anon"
    job_id = f"job_{int(time.time() * 1000)}"
    job_dir = BASE_UPLOAD_DIR / f"{job_id}_{user_safe}"
    job_dir.mkdir(parents=True, exist_ok=True)

    # 1) Save all uploaded files to disk
    saved_files_dict = {
        "spatial_h5ad": save_file(spatial_h5ad, job_dir),
        "single_cell_h5ad": save_file(single_cell_h5ad, job_dir),
        "gene_list_file": save_file(gene_list_file, job_dir),
        "multiome_rds": save_file(multiome_rds, job_dir),
        "fragments_tsv_gz": save_file(fragments_tsv_gz, job_dir),
        "fragments_tsv_gz_tbi": save_file(fragments_tsv_gz_tbi, job_dir),
        "genie3_network": save_file(genie3_network, job_dir),
        "sponge_networkanalysis": save_file(sponge_networkanalysis, job_dir),
        "sponge_networkinteractions": save_file(sponge_networkinteractions, job_dir),
        "liana_genie3_network": save_file(liana_genie3_network, job_dir),
        "liana_pathway_network": save_file(liana_pathway_network, job_dir),
    }


    # 2) Handle RDS to H5AD conversion if needed
    if use_multiome and saved_files_dict.get("multiome_rds"):
        print("Converting RDS to H5AD...")
        rds_path = saved_files_dict["multiome_rds"]
        h5ad_path = re.sub(r"\.rds$", ".h5ad", rds_path)
        log_path = Path(h5ad_path).with_suffix(".log")
        with log_path.open("w") as log_file:
            # Offloaded to a worker thread so this blocking Rscript call doesn't stall
            # the single asyncio event loop (and every other user's request) while it runs.
            result = await asyncio.to_thread(
                subprocess.run,
                [
                    "Rscript",
                    str(Path(__file__).resolve().parent / "rds_to_h5ad.R"),
                    "--rds_path", rds_path,
                    "--assay", "RNA",
                    "--h5ad_path", h5ad_path,
                ],
                stdout=log_file,
                stderr=log_file,
                text=True,
                check=False,
            )
        use_tangram = True
        single_cell_h5ad = h5ad_path
        saved_files_dict["single_cell_h5ad"] = h5ad_path

    # 3) Build structured UploadRequest using helper function
    upload_request = build_upload_request(
        email=email,
        dataset=dataset,
        saved_files=saved_files_dict,
        spatial_normalization=spatial_normalization,
        spatial_filtering=spatial_filtering,
        use_tangram=use_tangram,
        singlecell_filtering=singlecell_filtering,
        singlecell_normalization=singlecell_normalization,
        gene_selection_mode=gene_selection_mode,
        gene_list_column=gene_list_column,
        use_multiome=use_multiome,
        score_network=score_network,
        score_squidpy=score_squidpy,
        score_liana_plus=score_liana_plus,
        score_chromVar=score_chromVar,
        score_differential_motif_activity=score_differential_motif_activity,
        score_motif_enrichment=score_motif_enrichment,
        score_FootprintingBias=score_FootprintingBias,
        genome=genome,
        alg_viper=alg_viper,
        alg_aucell=alg_aucell,
        alg_gsva=alg_gsva,
        alg_ssgsea=alg_ssgsea,
        net_m_score_threshold=net_m_score_threshold,
        net_p_adjust=net_p_adjust,
        net_ensembl_id_col=net_ensembl_id_col,
        net_feature_col=net_feature_col,
        net_rna_types=net_rna_types,
        net_max_modules=net_max_modules,
        genie3_top_n_weights=genie3_top_n_weights,
        genie3_n_regulatory_genes=genie3_n_regulatory_genes,
        genie3_n_regulons=genie3_n_regulons,
        squidpy_moranI=squidpy_moranI,
        squidpy_moranI_n_perms=squidpy_moranI_n_perms,
        squidpy_moranI_two_tailed=squidpy_moranI_two_tailed,
        squidpy_moranI_corr_method=squidpy_moranI_corr_method,
        squidpy_gearyC=squidpy_gearyC,
        squidpy_gearyC_n_perms=squidpy_gearyC_n_perms,
        squidpy_gearyC_two_tailed=squidpy_gearyC_two_tailed,
        squidpy_gearyC_corr_method=squidpy_gearyC_corr_method,
        squidpy_centrality_score=squidpy_centrality_score,
        squidpy_centrality_score_cluster_key=squidpy_centrality_score_cluster_key,
        squidpy_co_occurrence=squidpy_co_occurrence,
        squidpy_co_occurrence_cluster_key=squidpy_co_occurrence_cluster_key,
        squidpy_co_occurrence_interval=squidpy_co_occurrence_interval,
        squidpy_co_occurrence_n_splits=squidpy_co_occurrence_n_splits,
        squidpy_neighborhood_enrichment=squidpy_neighborhood_enrichment,
        squidpy_neighborhood_enrichment_cluster_key=squidpy_neighborhood_enrichment_cluster_key,
        squidpy_neighborhood_enrichment_library_key=squidpy_neighborhood_enrichment_library_key,
        squidpy_neighborhood_enrichment_n_perms=squidpy_neighborhood_enrichment_n_perms,
        chromVar_moranI=chromVar_moranI,
        chromVar_moranI_n_perms=chromVar_moranI_n_perms,
        chromVar_moranI_two_tailed=chromVar_moranI_two_tailed,
        chromVar_moranI_corr_method=chromVar_moranI_corr_method,
        chromVar_gearyC=chromVar_gearyC,
        chromVar_gearyC_n_perms=chromVar_gearyC_n_perms,
        chromVar_gearyC_two_tailed=chromVar_gearyC_two_tailed,
        chromVar_gearyC_corr_method=chromVar_gearyC_corr_method,
        chromVar_differential_motif_activity=chromVar_differential_motif_activity,
        liana_composition_column=liana_composition_column,
    )

    # 3b) Convert UploadRequest to Params for OOP dataset structure
    try:
        params = Params.from_upload_request(upload_request)
        print(f"✓ Created Params from UploadRequest")
    except Exception as e:
        print(f"⚠ Could not create Params: {e}; will use raw UploadRequest")
        params = None

    # 4) Convert UploadRequest to dict for pipeline processing
    payload = upload_request.model_dump(exclude_none=False)

    # 5) Run analysis pipeline, bounded by MAX_CONCURRENT_PIPELINES so concurrent uploads
    #    queue instead of all piling onto the machine at once (see the constant's note).
    semaphore = get_pipeline_semaphore()
    if semaphore.locked():
        print(
            f"⏳ Pipeline slots full ({MAX_CONCURRENT_PIPELINES} running) — "
            f"queueing job {os.path.basename(job_dir)}",
            flush=True,
        )
    queued_at = datetime.now()
    async with semaphore:
        waited = (datetime.now() - queued_at).total_seconds()
        if waited > 1:
            print(f"▶ Starting queued job {os.path.basename(job_dir)} after {waited:.0f}s wait",
                  flush=True)
        out_dir = await calculate_scores_helper(job_dir, payload)

    print(f"\n=== DEBUG upload() ===")
    print(f"dataset: {dataset}")
    print(f"job_dir: {job_dir}")
    print(f"out_dir: {out_dir}")

    # 6) Identify output files
    adata_path = None
    selected_reason = None
    tangram_adata_path = None
    out_files = {}

    if out_dir is not None:
        out_dir = Path(out_dir)
        # Check for xenium cells file first
        xenium_cells_file = out_dir / "xenium_cells_with_grid_scores.h5ad"
        st_scores_file = out_dir / "adata_st_scores.h5ad"
        tg_scores_file = out_dir / "adata_tg_scores.h5ad"

        if xenium_cells_file.exists() and xenium_cells_file.is_file():
            adata_path = str(xenium_cells_file)
            selected_reason = "xenium_cells_with_grid_scores"
        elif st_scores_file.exists() and st_scores_file.is_file():
            adata_path = str(st_scores_file)
            selected_reason = "adata_st_scores"
        elif tg_scores_file.exists() and tg_scores_file.is_file():
            adata_path = str(tg_scores_file)
            selected_reason = "adata_tg_scores"
        else:
            adata_path = str(saved_files_dict.get("spatial_h5ad"))
            selected_reason = "original_spatial"


        tangram_adata_path = str(out_dir / "tangram_results.h5ad") if (out_dir / "tangram_results.h5ad").exists() else None
        geojson_path = os.path.join(job_dir, "hexagons.geojson")
        if geojson_path:
            out_files["geojson_path"] = f"/api/geojson/{job_id}_{user_safe}"
            print("geojson_path:", geojson_path)
            print("geojson input adata:", adata_path)
            print("geojson data_type:", dataset.lower())

            # Offloaded to a worker thread so this blocking call doesn't stall the
            # single asyncio event loop (and every other user's request) while it runs.
            await asyncio.to_thread(
                subprocess.run,
                [
                    "python3",
                    str(Path(__file__).resolve().parent / "visium_to_geojson.py"),
                    "--adata", adata_path,
                    "--outpath", geojson_path,
                    "--data_type", dataset.lower(),
                ],
                check=True,
            )
            print(f"✓ Generated GeoJSON at {geojson_path}")
        geojson_path = str(out_dir / "hexagons.geojson") if (out_dir / "hexagons.geojson").exists() else None

        # Network files
        if Path(out_dir / "genie_network_filtered_st.csv").exists():
            out_files["genie_network_path"] = str(out_dir / "genie_network_filtered_st.csv")
        if Path(out_dir / "sponge_network_filtered_st.csv").exists():
            out_files["sponge_network_path"] = str(out_dir / "sponge_network_filtered_st.csv")

        # Xenium-specific paths
        if Path(out_dir / "xenium_cells_with_grid_scores.h5ad").exists():
            out_files["xenium_grid_adata_path"] = str(out_dir / "xenium_cells_with_grid_scores.h5ad")

        # Multiome-specific paths (always-present outputs)
        multiome_always_present = [
            ("adata_st_scores.h5ad", "adata_st_scores_path"),
            ("adata_tg_scores.h5ad", "adata_tg_scores_path"),
            ("adata_map.h5ad", "adata_map_path"),
            ("adata_map.X.csv", "adata_map_X_csv_path"),
            ("adata_map.var.csv", "adata_map_var_csv_path"),
            ("calc_scores.log", "calc_scores_log_path"),
            ("global_motif_analysis.rds", "global_motif_analysis_path"),
        ]
        for filename, key in multiome_always_present:
            path = out_dir / filename
            if path.exists():
                out_files[key] = str(path)

        # Multiome-specific paths (conditional outputs)
        multiome_conditional = [
            ("motif_to_tf.csv", "motif_to_tf_csv_path"),
            ("spot_obj_chromvar.rds", "spot_obj_chromvar_path"),
            ("spot_obj_footprints.rds", "spot_obj_footprints_path"),
            ("dissociated_obj_footprints.rds", "dissociated_obj_footprints_path"),
            ("chromvar_scores.csv", "chromvar_scores_csv_path"),
        ]

        for filename, key in multiome_conditional:
            path = out_dir / filename
            if path.exists():
                out_files[key] = str(path)

        # Multiome dict-based paths (diff_motif_activity_csv_paths, footprint_pdf_paths)
        # These are typically in subdirectories, scan for them if multiome was enabled
        multiome_dir = out_dir / "multiome"
        if multiome_dir.exists():
            diff_motif_csvs = {}
            footprint_pdfs = {}

            for item in multiome_dir.iterdir():
                if item.is_file():
                    if "diff_motif_activity" in item.name and item.suffix == ".csv":
                        # Extract comparison name from filename (if pattern is known)
                        comparison = item.stem.replace("diff_motif_activity_", "").replace("_comparison", "")
                        diff_motif_csvs[comparison] = str(item)
                    elif item.suffix == ".pdf" and "footprint" in item.name:
                        # Extract motif ID from filename (if pattern is known)
                        motif_id = item.stem.replace("footprint_", "").replace("_pdf", "")
                        footprint_pdfs[motif_id] = str(item)

            if diff_motif_csvs:
                out_files["diff_motif_activity_csv_paths"] = diff_motif_csvs
            if footprint_pdfs:
                out_files["footprint_pdf_paths"] = footprint_pdfs

    if adata_path is None:
        adata_path = saved_files_dict.get("spatial_h5ad")
        selected_reason = "fallback_to_input"

    out_files["adata_path"] = adata_path
    if tangram_adata_path:
        out_files["tangram_adata_path"] = tangram_adata_path

    payload["output_files"] = out_files

    # 7) Create and register Dataset object if Params were successfully created
    if params is not None and adata_path:
        try:
            dataset_obj = DatasetFactory.create_dataset(
                params=params,
                dataset_id=f"{job_id}_{user_safe}",
                user=raw_username,
                adata_path=adata_path,
                tangram_adata_path=tangram_adata_path,
                geojson_path=out_files.get("geojson_path"),
                genie_network_path=out_files.get("genie_network_path"),
                sponge_network_path=out_files.get("sponge_network_path"),
                # Xenium-specific
                xenium_grid_adata_path=out_files.get("xenium_grid_adata_path"),
                # Multiome: always-present
                adata_st_scores_path=out_files.get("adata_st_scores_path"),
                adata_tg_scores_path=out_files.get("adata_tg_scores_path"),
                adata_map_path=out_files.get("adata_map_path"),
                adata_map_X_csv_path=out_files.get("adata_map_X_csv_path"),
                adata_map_var_csv_path=out_files.get("adata_map_var_csv_path"),
                calc_scores_log_path=out_files.get("calc_scores_log_path"),
                global_motif_analysis_path=out_files.get("global_motif_analysis_path"),
                # Multiome: conditional
                motif_to_tf_csv_path=out_files.get("motif_to_tf_csv_path"),
                spot_obj_chromvar_path=out_files.get("spot_obj_chromvar_path"),
                spot_obj_footprints_path=out_files.get("spot_obj_footprints_path"),
                dissociated_obj_footprints_path=out_files.get("dissociated_obj_footprints_path"),
                chromvar_scores_csv_path=out_files.get("chromvar_scores_csv_path"),
                diff_motif_activity_csv_paths=out_files.get("diff_motif_activity_csv_paths"),
                footprint_pdf_paths=out_files.get("footprint_pdf_paths"),
            )
            dataset_registry.register_uploaded_dataset(dataset=dataset_obj)
            print(f"✓ Registered Dataset: {dataset_obj.id}")
        except Exception as e:
            print(f"⚠ Could not register Dataset object: {e}")
            import traceback
            traceback.print_exc()

    # 8) Persist config for reproducibility
    (job_dir / f"{job_id}_config.json").write_text(
        json.dumps(payload, indent=2, default=str), encoding="utf-8"
    )

    # 9) Return clean JSON response
    return payload

@app.post("/api/on_demand_grn_evaluation", dependencies=[Depends(cookie)])
async def on_demand_grn_evaluation(
    dataset_id: str = Form(...),
    grn_evaluation_obs_key: str = Form(...),
    grn_evaluation_cluster: str = Form(...),
    grn_evaluation_name: str = Form(...),
    grn_evaluation_gene_set: Optional[str] = Form(None),
    grn_evaluation_use_prior_grn: bool = Form(False),
    grn_prior_network: Optional[UploadFile] = File(None),
    session_data: "SessionData" = Depends(verifier),
):
    """
    On-demand GRN evaluation computation endpoint.

    Accepts GRN evaluation parameters and optionally a prior GRN network file.
    For now: stores params and returns output path.
    TODO: Invoke pipeline script with these parameters.
    """
    try:
        print(f"=== On-demand GRN Evaluation ===")
        print(f"Dataset ID: {dataset_id}")
        print(f"Obs Key: {grn_evaluation_obs_key}")
        print(f"Cluster: {grn_evaluation_cluster}")
        print(f"GRN Name: {grn_evaluation_name}")
        print(f"Gene Set: {grn_evaluation_gene_set}")
        print(f"Use Prior GRN: {grn_evaluation_use_prior_grn}")
        print(f"Prior Network File: {grn_prior_network.filename if grn_prior_network else 'None'}")

        # 1. Resolve the dataset from registry
        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        adata_path = dataset_dict.get("adata_path")
        if not adata_path:
            raise HTTPException(status_code=404, detail="Dataset not found")

        # 2. Job directory is the parent of adata
        job_dir = Path(adata_path).resolve().parent

        # 3. Output will be in on_demand directory
        output_dir = job_dir / "multiome" / "GRN_evaluation" / "on_demand" / grn_evaluation_name
        output_dir.mkdir(parents=True, exist_ok=True)

        # TODO: Start script here with parameters:
        # - obs_key: grn_evaluation_obs_key
        # - cluster: grn_evaluation_cluster
        # - gene_set: grn_evaluation_gene_set
        # - use_prior_grn: grn_evaluation_use_prior_grn
        # - prior_grn_file: save and pass path if grn_prior_network uploaded
        # - output_dir: output_dir

        # If prior GRN file uploaded, save it
        if grn_prior_network:
            prior_grn_path = output_dir / "prior_grn.csv"
            contents = await grn_prior_network.read()
            with open(prior_grn_path, 'wb') as f:
                f.write(contents)
            print(f"✓ Saved prior GRN file to {prior_grn_path}")

        print(f"✓ On-demand GRN evaluation params accepted")
        print(f"Output directory: {output_dir}")

        return {
            "status": "accepted",
            "grn_evaluation_name": grn_evaluation_name,
            "output_path": str(output_dir),
            "message": "GRN evaluation parameters accepted. Pipeline will process shortly."
        }

    except HTTPException:
        raise
    except Exception as e:
        print(f"✗ Error in on_demand_grn_evaluation: {e}")
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/grn_evaluation/{dataset_id}/available_runs", dependencies=[Depends(cookie)])
async def list_grn_evaluation_runs(
    dataset_id: str,
    session_data: "SessionData" = Depends(verifier),
):
    """List available on-demand GRN evaluation runs for a dataset"""
    try:
        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        adata_path = dataset_dict.get("adata_path")
        if not adata_path:
            raise HTTPException(status_code=404, detail="Dataset not found")

        job_dir = Path(adata_path).resolve().parent
        runs = GrnEvaluationUtils.list_available_runs(job_dir)
        return {"runs": runs}
    except HTTPException:
        raise
    except Exception as e:
        print(f"Error listing GRN runs: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/grn_evaluation/{dataset_id}/{evaluation_name}/graph", dependencies=[Depends(cookie)])
async def get_grn_graph(
    dataset_id: str,
    evaluation_name: str,
    filter_mode: str = "full",
    session_data: "SessionData" = Depends(verifier),
):
    """
    Fetch GRN graph with optional filtering.
    filter_mode: 'prior' (priorTF nodes only), 'extended' (no red/yellow), 'full' (no filter)
    """
    try:
        if filter_mode not in ["prior", "extended", "full"]:
            filter_mode = "full"

        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        adata_path = dataset_dict.get("adata_path")
        job_dir = Path(adata_path).resolve().parent

        # Try on-demand first, then initial_upload
        eval_path = GrnEvaluationUtils.get_grn_evaluation_path(
            job_dir, evaluation_name, source="both"
        )

        if not eval_path:
            raise HTTPException(status_code=404, detail="GRN evaluation not found")

        graph_path = eval_path / "graph.json"
        if not graph_path.exists():
            raise HTTPException(status_code=404, detail="Graph file not found")

        graph_data = GrnEvaluationUtils.load_graph_json(graph_path)
        if not graph_data:
            raise HTTPException(status_code=500, detail="Failed to load graph")

        # Apply filter
        filtered_graph = GrnEvaluationUtils.filter_graph_by_mode(graph_data, filter_mode)
        return filtered_graph
    except HTTPException:
        raise
    except Exception as e:
        print(f"Error loading GRN graph: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/grn_evaluation/{dataset_id}/{evaluation_name}/plots", dependencies=[Depends(cookie)])
async def list_grn_plots(
    dataset_id: str,
    evaluation_name: str,
    session_data: "SessionData" = Depends(verifier),
):
    """List available plot images for a GRN evaluation run (peak_plots and motif_plots)"""
    try:
        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        adata_path = dataset_dict.get("adata_path")
        job_dir = Path(adata_path).resolve().parent

        eval_path = GrnEvaluationUtils.get_grn_evaluation_path(
            job_dir, evaluation_name, source="both"
        )

        if not eval_path:
            raise HTTPException(status_code=404, detail="GRN evaluation not found")

        plots = GrnEvaluationUtils.list_plot_images(eval_path)
        return plots
    except HTTPException:
        raise
    except Exception as e:
        print(f"Error listing GRN plots: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/grn_evaluation/{dataset_id}/{evaluation_name}/image/{image_name}", dependencies=[Depends(cookie)])
async def get_grn_image(
    dataset_id: str,
    evaluation_name: str,
    image_name: str,
    session_data: "SessionData" = Depends(verifier),
):
    """Serve PNG image for GRN evaluation (from peak_plots or motif_plots)"""
    try:
        # Sanitize filename to prevent directory traversal
        image_name = _sanitize_filename(image_name)

        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        adata_path = dataset_dict.get("adata_path")
        job_dir = Path(adata_path).resolve().parent

        eval_path = GrnEvaluationUtils.get_grn_evaluation_path(
            job_dir, evaluation_name, source="both"
        )

        if not eval_path:
            raise HTTPException(status_code=404, detail="GRN evaluation not found")

        # Search for image in peak_plots and motif_plots subdirectories
        matches = []
        for subdir in ["peak_plots", "motif_plots"]:
            subdir_path = eval_path / subdir
            if subdir_path.exists():
                img_path = subdir_path / image_name
                if img_path.exists() and img_path.is_file():
                    matches.append(img_path)

        if not matches:
            raise HTTPException(status_code=404, detail="Image not found")

        return FileResponse(matches[0], media_type="image/png")
    except HTTPException:
        raise
    except Exception as e:
        print(f"Error serving GRN image: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/grn_evaluation/{dataset_id}/{evaluation_name}/stats/{stat_type}", dependencies=[Depends(cookie)])
async def get_grn_stats(
    dataset_id: str,
    evaluation_name: str,
    stat_type: str,
    session_data: "SessionData" = Depends(verifier),
):
    """
    Fetch peak or motif stats as JSON.
    For on-demand: reads from CSV file
    For initial_upload: reads from meta dict if available
    stat_type: 'peak' or 'motif'
    """
    try:
        if stat_type not in ["peak", "motif"]:
            raise HTTPException(status_code=400, detail="Invalid stat type")

        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        adata_path = dataset_dict.get("adata_path")
        job_dir = Path(adata_path).resolve().parent

        eval_path = GrnEvaluationUtils.get_grn_evaluation_path(
            job_dir, evaluation_name, source="both"
        )

        if not eval_path:
            raise HTTPException(status_code=404, detail="GRN evaluation not found")

        # Try to load from CSV (on-demand)
        csv_name = f"{stat_type}_stats.csv"
        csv_path = eval_path / csv_name

        if csv_path.exists():
            stats = GrnEvaluationUtils.read_csv_as_json(csv_path)
            if stats:
                return stats

        # Try to load from meta (initial_upload)
        # Load the AnnData and check uns for stats
        try:
            adata = _load_adata_cached(str(adata_path))
            meta_dict = adata.uns.get("meta", {})

            # Convert meta stats to standard format if available
            stats_by_name = meta_dict.get(f"{stat_type}_stats", {})
            if isinstance(stats_by_name, dict) and evaluation_name in stats_by_name:
                stats_data = stats_by_name[evaluation_name]
                # Convert to rows/columns format
                if isinstance(stats_data, dict):
                    return stats_data
        except:
            pass

        raise HTTPException(status_code=404, detail="Stats not found")
    except HTTPException:
        raise
    except Exception as e:
        print(f"Error loading GRN stats: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.post("/api/grn_evaluation/{dataset_id}/register_on_demand", dependencies=[Depends(cookie)])
async def register_on_demand_grn_run(
    dataset_id: str,
    grn_evaluation_name: str = Form(...),
    session_data: "SessionData" = Depends(verifier),
):
    """
    Register an on-demand GRN evaluation run to the dataset.
    This updates the dataset registry with the on-demand GRN metadata.
    """
    try:
        if not grn_evaluation_name:
            raise HTTPException(status_code=400, detail="grn_evaluation_name required")

        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)

        # Update dataset registry with on-demand GRN info
        # This is optional - mainly for tracking purposes
        # The dataset already knows about initial_upload GRNs via grn_evaluation_name field

        return {
            "success": True,
            "message": f"GRN run '{grn_evaluation_name}' can now be accessed",
            "grn_evaluation_name": grn_evaluation_name
        }
    except HTTPException:
        raise
    except Exception as e:
        print(f"Error registering GRN run: {e}")
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/datasets", dependencies=[Depends(cookie)])
async def get_datasets(session_data: SessionData = Depends(verifier)):
    """
    Return all available datasets for the current user + builtin datasets + shared datasets.
    Filters out datasets with missing files.
    Returns Dataset objects serialized as JSON.
    """
    try:
        # Get all datasets (already serialized as dicts)
        all_datasets = dataset_registry.get_all_datasets(as_dict=True)
        print(f"Fetching datasets for user: {session_data.username}")

        # Build response: filter out datasets with missing files
        datasets_json = {
            "builtin": {},
            "uploaded": {},
        }

        # Process builtin datasets
        for dataset_id, dataset_dict in all_datasets.get("builtin", {}).items():
            adata_path = dataset_dict.get("adata_path")
            if adata_path and Path(adata_path).exists():
                datasets_json["builtin"][dataset_id] = dataset_dict
                print(f"✓ Included builtin dataset: {dataset_id}")
            else:
                print(f"✗ Skipped builtin dataset {dataset_id}: missing adata at {adata_path}")

        # Process user's uploaded datasets
        user = session_data.username
        for dataset_id, dataset_dict in all_datasets.get("uploaded", {}).items():
            if dataset_dict.get("user") == user:
                adata_path = dataset_dict.get("adata_path")
                if adata_path and Path(adata_path).exists():
                    datasets_json["uploaded"][dataset_id] = dataset_dict
                    print(f"✓ Included uploaded dataset: {dataset_id}")
                else:
                    print(f"✗ Skipped uploaded dataset {dataset_id}: missing adata at {adata_path}")

        print(f"Returning datasets: {list(datasets_json['builtin'].keys())} builtin + {list(datasets_json['uploaded'].keys())} uploaded")
        return datasets_json
    except Exception as e:
        print(f"✗ Error in get_datasets: {e}")
        import traceback
        traceback.print_exc()
        raise


@app.get("/api/dataset/{dataset_id}/capabilities", dependencies=[Depends(cookie)])
async def get_dataset_capabilities(dataset_id: str, session_data: SessionData = Depends(verifier)):
    """
    Return capability flags for a dataset without loading it into session.
    Allows frontend to determine what features/tabs should be available.

    Returns:
        {
            "has_gene_expression": bool,
            "has_regulatory_scores": bool,
            "has_networks": bool,
            "has_tangram": bool,
            "has_multiome": bool,
            "has_chromvar": bool,
            "has_footprinting": bool,
            "has_differential_motif_activity": bool,
            "has_liana": bool,
            "has_squidpy": bool,
        }
    """
    try:
        dataset = dataset_registry.get_dataset_by_id(dataset_id, as_dict=False)
        if not dataset:
            raise HTTPException(status_code=404, detail=f"Dataset {dataset_id} not found")

        # Determine capabilities based on dataset fields and paths
        swarm_paths = ((getattr(dataset, "metadata", None) or {}).get("swarm") or {}).get("paths") or {}
        has_networks = bool(
            dataset.genie_network_path or dataset.sponge_network_path
            or swarm_paths.get("genie_subnets_path") or swarm_paths.get("sponge_subnets_path")
        )
        capabilities = {
            "has_gene_expression": bool(dataset.adata_path and Path(dataset.adata_path).exists()),
            "has_regulatory_scores": has_networks,
            "has_networks": has_networks,
            "has_tangram": dataset.use_tangram if hasattr(dataset, 'use_tangram') else False,
            "has_multiome": dataset.use_multiome if hasattr(dataset, 'use_multiome') else False,
            "has_chromvar": dataset.use_chromvar if hasattr(dataset, 'use_chromvar') else False,
            "has_chromvar_moranI": dataset.use_moranI if hasattr(dataset, 'use_moranI') else False,
            "has_chromvar_gearyC": dataset.use_gearyC if hasattr(dataset, 'use_gearyC') else False,
            "has_footprinting": dataset.use_footprinting if hasattr(dataset, 'use_footprinting') else False,
            "has_differential_motif_activity": dataset.use_differential_motif_activity if hasattr(dataset, 'use_differential_motif_activity') else False,
            "has_liana": False,  # Would need to check metadata
            "has_squidpy": False,  # Would need to check metadata
            "dataset_type": getattr(dataset, 'type', 'unknown'),
        }

        return capabilities
    except HTTPException:
        raise
    except Exception as e:
        print(f"✗ Error in get_dataset_capabilities: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))

        return capabilities
    except HTTPException:
        raise
    except Exception as e:
        print(f"✗ Error in get_dataset_capabilities: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/unregistered_datasets", dependencies=[Depends(cookie)])
async def get_unregistered_datasets(session_data: SessionData = Depends(verifier)):
    """
    Get list of unregistered datasets from uploads folder.
    Used by popup dialog to show what datasets can be recovered/registered.
    """
    try:
        unregistered = dataset_registry.get_unregistered_datasets(BASE_UPLOAD_DIR)
        print(f"Found {len(unregistered)} unregistered datasets")
        return {"datasets": unregistered}
    except Exception as e:
        print(f"✗ Error in get_unregistered_datasets: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


@app.post("/api/register_dataset", dependencies=[Depends(cookie)])
async def register_dataset(
    dataset_id: str,
    session_data: SessionData = Depends(verifier)
):
    """
    Register an unregistered dataset from its config file.
    The dataset_id corresponds to the job directory name.
    """
    try:
        job_dir = BASE_UPLOAD_DIR / dataset_id

        # Look for config file matching pattern job_*_config.json
        config_files = list(job_dir.glob("job_*_config.json"))

        if not config_files:
            raise HTTPException(
                status_code=404,
                detail=f"Config file not found for dataset {dataset_id}"
            )

        config_file = config_files[0]  # Use first match

        # Register the dataset using the current user
        dataset = dataset_registry.register_dataset_from_config(
            config_file=config_file,
            user=session_data.username
        )

        print(f"✓ Registered dataset {dataset_id} for user {session_data.username}")
        return {
            "success": True,
            "message": f"Dataset {dataset_id} registered successfully",
            "dataset": dataset.to_dict()
        }
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        print(f"✗ Error registering dataset: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


@app.post("/api/delete_unregistered_dataset", dependencies=[Depends(cookie)])
async def delete_unregistered_dataset(
    dataset_id: str,
    session_data: SessionData = Depends(verifier)
):
    """
    Delete an unregistered dataset's directory.
    Only unregistered datasets can be deleted via this endpoint.
    """
    try:
        # Verify it's actually unregistered
        if dataset_id in dataset_registry.datasets.get("uploaded", {}):
            raise HTTPException(
                status_code=400,
                detail=f"Dataset {dataset_id} is already registered. Use dataset deletion instead."
            )

        job_dir = BASE_UPLOAD_DIR / dataset_id
        if not job_dir.exists():
            raise HTTPException(
                status_code=404,
                detail=f"Dataset directory not found: {dataset_id}"
            )

        success = dataset_registry.delete_unregistered_dataset(
            dataset_id=dataset_id,
            uploads_dir=BASE_UPLOAD_DIR,
            delete_files=True
        )

        if success:
            print(f"✓ Deleted unregistered dataset {dataset_id}")
            return {
                "success": True,
                "message": f"Dataset {dataset_id} deleted successfully"
            }
        else:
            raise HTTPException(
                status_code=500,
                detail=f"Failed to delete dataset {dataset_id}"
            )
    except HTTPException:
        raise
    except Exception as e:
        print(f"✗ Error deleting dataset: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/geojson/{dataset_id}", dependencies=[Depends(cookie)])
async def get_geojson(
    dataset_id: str,
    request: Request,
    session_data: SessionData = Depends(verifier),
):
    """Serve GeoJSON files for datasets.

    The file is served untransformed (the compact `meta.constant_properties` layout is written by
    visium_to_geojson.py, not rewritten here), as a gzip copy built once per (path, mtime, size)
    (geojson_cache.py) with ETag / Last-Modified, so a reload is a 304.
    """
    try:
        if dataset_id in ("", ".", "..") or "/" in dataset_id or "\\" in dataset_id or "\x00" in dataset_id:
            raise HTTPException(status_code=404, detail="GeoJSON file not found")
        if not dataset_id.startswith("builtin_"):
            # A registered upload belongs to its owner (or is shared). An unregistered job dir
            # ({job_id}_{user_safe}, see the upload route) is served only to the user whose name it
            # carries; for everyone else it does not exist (404, not 403, so its existence is not revealed).
            registered = dataset_registry.get_all_datasets(as_dict=True).get("uploaded", {}).get(dataset_id)
            if registered:
                if registered.get("user") not in {session_data.username, "__shared__"}:
                    raise HTTPException(status_code=403, detail=f"Dataset '{dataset_id}' is not visible")
            else:
                user_safe = _sanitize_filename(session_data.username) or "anon"
                if not dataset_id.endswith(f"_{user_safe}"):
                    raise HTTPException(status_code=404, detail="GeoJSON file not found")
        # Construct path from dataset_id - uploaded datasets have format: {job_id}_{user_safe}
        # Builtin datasets have format: builtin_{name}

        if dataset_id.startswith("builtin_"):
            geojson_path = None
            base_path = Path(__file__).parent

            # 1. Match from DEFAULT_DATASETS directory
            match_conf = next((d for d in DEFAULT_DATASETS if d["id"] == dataset_id), None)
            if match_conf:
                geojson_file = match_conf.get("geojson_file", "hexagons.geojson")
                candidate = base_path / match_conf.get("dir", "data") / geojson_file
                if candidate.exists():
                    geojson_path = candidate

            # 2. Match from dataset directory name directly
            if not geojson_path or not geojson_path.exists():
                dir_name = dataset_id.replace("builtin_", "")
                candidate = base_path / "data" / dir_name / "hexagons.geojson"
                if candidate.exists():
                    geojson_path = candidate

            # 3. Fallbacks (legacy root backend/data or frontend/public/assets)
            if not geojson_path or not geojson_path.exists():
                candidate_paths = [
                    Path(__file__).parent / "data" / "hexagons.geojson",
                    Path(__file__).resolve().parent.parent / "frontend" / "public" / "assets" / "hexagons.geojson",
                    Path("/app/backend/data/hexagons.geojson"),
                    Path("/app/frontend/public/assets/hexagons.geojson"),
                ]
                geojson_path = next((path for path in candidate_paths if path.exists()), candidate_paths[0])

            print(f"[DEBUG] Looking for builtin geojson at: {geojson_path}")
        else:
            # Uploaded dataset - extract job_id from dataset_id format: job_TIMESTAMP_USER
            # The directory is created as: job_TIMESTAMP_USER
            geojson_path = BASE_UPLOAD_DIR / dataset_id / "hexagons.geojson"
            print(f"[DEBUG] Looking for uploaded geojson at: {geojson_path}")

        if not geojson_path.exists():
            print(f"[ERROR] GeoJSON file not found at {geojson_path}")
            raise HTTPException(status_code=404, detail=f"GeoJSON file not found: {geojson_path}")

        print(f"[DEBUG] Serving geojson from: {geojson_path}")
        gzip_ok = geojson_cache.accepts_gzip(request.headers.get("accept-encoding"))
        # private: the data is per-session-authorised, so no shared cache may store it.
        # no-cache: the browser may keep its copy but must revalidate (ETag -> 304); the file is
        # regenerated in place (e.g. a new hexagon radius), and a changed mtime/size changes the ETag.
        headers = {
            "Cache-Control": "private, no-cache",
            "Vary": "Accept-Encoding",
            "Last-Modified": geojson_cache.last_modified_for(geojson_path),
        }
        gz_path = await asyncio.to_thread(geojson_cache.ensure_gzip, geojson_path) if gzip_ok else None
        headers["ETag"] = geojson_cache.etag_for(geojson_path, gzipped=gz_path is not None)

        if geojson_cache.is_not_modified(
            request.headers.get("if-none-match"),
            request.headers.get("if-modified-since"),
            headers["ETag"],
            geojson_path.stat().st_mtime,
        ):
            return Response(status_code=304, headers=headers)

        if gz_path is not None:
            # Content-Encoding is set, so GZipMiddleware leaves the body alone
            headers["Content-Encoding"] = "gzip"
            return FileResponse(
                gz_path,
                media_type="application/geo+json",
                filename=f"{dataset_id}.geojson",
                headers=headers,
            )
        # No gzip support, or the copy could not be built: the plain file (GZipMiddleware compresses
        # on the fly where the client accepts it)
        return FileResponse(
            geojson_path,
            media_type="application/geo+json",
            filename=f"{dataset_id}.geojson",
            headers=headers,
        )
    except HTTPException:
        raise
    except Exception as e:
        print(f"[ERROR] Exception in get_geojson: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


@app.get("/api/tf_graph/{dataset_id}", dependencies=[Depends(cookie)])
async def get_tf_graph(
    dataset_id: str,
    session_data: SessionData = Depends(verifier),
):
    """Serve TF graph JSON files for datasets"""
    try:
        # Authorize dataset access for current user
        dataset_dict = _resolve_dataset_dict(session_data, dataset_id)
        tf_graph_path = dataset_dict.get("tf_graph_path")

        if not tf_graph_path:
            print(f"[ERROR] Dataset {dataset_id} has no tf_graph_path")
            raise HTTPException(status_code=404, detail=f"TF graph not available for dataset {dataset_id}")

        # Normalize the path
        tf_graph_path = Path(tf_graph_path).resolve()

        if not tf_graph_path.exists():
            print(f"[ERROR] TF graph file not found at {tf_graph_path}")
            raise HTTPException(status_code=404, detail=f"TF graph file not found: {tf_graph_path}")

        print(f"[DEBUG] Serving tf_graph from: {tf_graph_path}")
        return FileResponse(
            tf_graph_path,
            media_type="application/json",
            filename="graph.json"
        )
    except HTTPException:
        raise
    except Exception as e:
        print(f"[ERROR] Exception in get_tf_graph: {e}")
        import traceback
        traceback.print_exc()
        raise HTTPException(status_code=500, detail=str(e))


async def get_hexagon(user: str, subdir: str, filename: str):
    """
    file_path = Path("./uploads") / filename
    if file_path.exists() and file_path.is_file():
        return FileResponse(str(file_path))
    """
    file_path = BASE_UPLOAD_DIR / Path(user) / Path(subdir) / filename
    if file_path.exists() and file_path.is_file():
        return FileResponse(str(file_path))
    raise HTTPException(status_code=404, detail="File not found")

@app.post("/create_session")
async def create_session(request: Request, response: Response):
    """
    Identifies the caller purely from its session cookie: the client can no
    longer choose its own username (that was an ownership-check bypass,
    since dataset ownership is checked as `owner == session_data.username`).

    If the request already carries a valid, known session cookie, that
    session is reused as-is so a returning user keeps seeing their own
    uploads. Otherwise a fresh, server-generated identity is created.

    Example: `curl -c cookies.txt -X POST http://127.0.0.1:3000/create_session`
    """
    try:
        existing_session_id = cookie(request)
        existing_data = await backend.read(existing_session_id)
    except HTTPException:
        existing_data = None

    if existing_data is not None:
        return {"username": existing_data.username, "is_new": False}

    session = uuid4()
    data = SessionData(username=str(session))
    await backend.create(session, data)
    cookie.attach_to_response(response, session)

    return {"username": data.username, "is_new": True}


@app.get("/whoami", dependencies=[Depends(cookie)])
async def whoami(session_data: SessionData = Depends(verifier)):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/whoami`
    """
    return session_data.username


@app.post("/delete_session")
async def del_session(response: Response, session_id: UUID = Depends(cookie)):
    """
    Example: `curl -b cookies.txt -X POST http://127.0.0.1:3000/delete_session`
    """
    try:
        await backend.delete(session_id)
    except KeyError:
        pass

    cookie.delete_from_response(response)
    return "deleted session"


@app.post("/read_adata")
async def read_adata(
    adata_path: AnnDataPath, session_id: UUID = Depends(cookie)
):
    """
    Example:
    ```
    curl -b cookies.txt \
    -H "Content-Type: application/json" \
    -X POST http://127.0.0.1:3000/read_adata \
    -d '{"path": "data/adata.h5ad"}'
    ```
    """
    session_data = await _read_or_restore_session(session_id)

    session_data.adata_path = adata_path.path

    # Try to infer dataset_id from the path by looking it up in registry
    try:
        all_datasets = dataset_registry.get_all_datasets(as_dict=True)
        for dtype in ["builtin", "uploaded"]:
            for dataset_id, dataset_dict in all_datasets.get(dtype, {}).items():
                if dataset_dict.get("adata_path") == adata_path.path:
                    session_data.current_dataset_id = dataset_id
                    print(f"Inferred current_dataset_id from adata_path: {dataset_id}")
                    break
    except Exception as e:
        print(f"Could not infer dataset_id: {e}")

    print(f"Setting adata path to: {adata_path.path}")

    await backend.update(session_id, session_data)
    return {"status": "ok"}


@app.get("/download_adata", dependencies=[Depends(cookie)])
async def download_adata(session_data: SessionData = Depends(verifier)):
    file_path = session_data.adata_path
    if not os.path.exists(file_path):
        return {"error": "File not found"}
    return FileResponse(
        file_path,
        media_type="application/octet-stream",
        filename="map.h5ad",
    )


@app.post("/read_network_genie")
async def read_network_genie(
    genie_network_path: GenieNetworkPath, session_id: UUID = Depends(cookie)
):
    """
    Example:
    ```
    curl -b cookies.txt \
    -H "Content-Type: application/json" \
    -X POST http://127.0.0.1:3000/read_networks \
    -d '{"path": "data/networks.json"}'
    ```
    """

    session_data = await _read_or_restore_session(session_id)

    if genie_network_path.path and not os.path.exists(genie_network_path.path):
        raise HTTPException(status_code=400, detail="TF-GRN network file not found")
    elif genie_network_path.path:
        session_data.genie_network_path = genie_network_path.path
    elif not genie_network_path.path:
        session_data.genie_network_path = None
    await backend.update(session_id, session_data)

    return {"status": "ok"}


@app.post("/read_network_sponge")
async def read_network_sponge(sponge_network_path: SpongeNetworksPath, session_id: UUID = Depends(cookie)
):
    """
    Example:
    ```
    curl -b cookies.txt \
    -H "Content-Type: application/json" \
    -X POST http://127.0.0.1:3000/read_sponge_network \
    -d '{"path": "data/sponge_network.json"}'
    ```
     """
    session_data = await _read_or_restore_session(session_id)

    if sponge_network_path.path and not os.path.exists(sponge_network_path.path):
        raise HTTPException(status_code=400, detail="Sponge network file not found")
    elif sponge_network_path.path:
        session_data.sponge_network_path = sponge_network_path.path
    elif not sponge_network_path.path:
        session_data.sponge_network_path = None

    await backend.update(session_id, session_data)

    return {"status": "ok"}


@app.get("/geneset_connections_genie", dependencies=[Depends(cookie)])
async def get_geneset_connections_genie(
    gene_set_name: str,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier)
):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/geneset_connections`
    """
    swarm_result = _swarm_connections(_swarm_info(session_data, dataset_id), "genie", gene_set_name)
    if swarm_result is not None:
        return swarm_result

    genie_network_path = _resolve_network_path(
        session_data,
        dataset_id,
        "genie_network_path",
        session_data.genie_network_path,
    )

    if not genie_network_path:
        return {"connections": [], "slider_data": {}}

    # Get the geneset from the name
    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)

    # Check if genie_genesets exists in adata.uns
    if "genie_genesets" not in adata.uns:
        return {"connections": [], "slider_data": {}}

    gene_set = adata.uns["genie_genesets"].get(gene_set_name, None)
    if gene_set is None and hasattr(adata.uns["genie_genesets"], "keys"):
        lower_to_key = {str(k).lower(): k for k in adata.uns["genie_genesets"].keys()}
        matched_key = lower_to_key.get(gene_set_name.lower())
        if matched_key:
            gene_set = adata.uns["genie_genesets"][matched_key]
            gene_set_name = matched_key

    if gene_set is None:
        gene_set = [gene_set_name]
    else:
        gene_set = list(gene_set) + [gene_set_name]

    # Get connections from genie_network
    connections, slider_data = get_subnetwork_data(
        genie_network_path, gene_set, "genie"
    )

    # Write to dict
    connections = connections.to_dict(orient="records")

    return {"connections": connections, "slider_data": slider_data, "gene_set_name": gene_set_name}


@app.get("/geneset_connections_sponge", dependencies=[Depends(cookie)])
async def get_geneset_connections_sponge(
    gene_set_name: str,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier)
):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/geneset_connections`
    """
    swarm_result = _swarm_connections(_swarm_info(session_data, dataset_id), "sponge", gene_set_name)
    if swarm_result is not None:
        return swarm_result

    sponge_network_path = _resolve_network_path(
        session_data,
        dataset_id,
        "sponge_network_path",
        session_data.sponge_network_path,
    )

    # Get the geneset from the name
    if not sponge_network_path:
        return {"connections": [], "slider_data": {}}

    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)

    if "sponge_genesets" not in adata.uns:
        return {"connections": [], "slider_data": {}}

    gene_set = adata.uns["sponge_genesets"].get(gene_set_name, None)
    if gene_set is None and hasattr(adata.uns["sponge_genesets"], "keys"):
        lower_to_key = {str(k).lower(): k for k in adata.uns["sponge_genesets"].keys()}
        matched_key = lower_to_key.get(gene_set_name.lower())
        if matched_key:
            gene_set = adata.uns["sponge_genesets"][matched_key]
            gene_set_name = matched_key

    if gene_set is None:
        gene_set = [gene_set_name]
    else:
        gene_set = list(gene_set) + [gene_set_name]

    # Get connections from sponge_network
    connections, slider_data = get_subnetwork_data(
        sponge_network_path, gene_set, "sponge"
    )
    connections = connections.to_dict(orient="records")

    return {"connections": connections, "slider_data": slider_data, "gene_set_name": gene_set_name}


_PROGENY_CSV = Path(__file__).resolve().parent / "data" / "progeny_model_human.csv"
_PROGENY_CACHE: Optional[pd.DataFrame] = None


@app.get("/api/progeny_genes", dependencies=[Depends(cookie)])
async def get_progeny_genes(pathway: str):
    """
    PROGENy footprint genes of one pathway (human model, top 100 per pathway; decoupler `op.progeny`).
    Returns {"pathway", "genes": [{"gene", "weight", "p_value"}]}, sorted by |weight| descending.
    """
    global _PROGENY_CACHE
    if _PROGENY_CACHE is None:
        if not _PROGENY_CSV.is_file():
            raise HTTPException(status_code=404, detail="PROGENy model file not installed")
        _PROGENY_CACHE = pd.read_csv(_PROGENY_CSV)
    df = _PROGENY_CACHE
    sub = df[df["source"].str.lower() == pathway.strip().lower()]
    if sub.empty:
        raise HTTPException(status_code=404, detail=f"No PROGENy model for pathway '{pathway}'")
    sub = sub.reindex(sub["weight"].abs().sort_values(ascending=False).index)
    genes = [
        {"gene": r.target, "weight": float(r.weight), "p_value": None if pd.isna(r.p_value) else float(r.p_value)}
        for r in sub.itertuples()
    ]
    return {"pathway": str(sub["source"].iloc[0]), "genes": genes}


@app.get("/api/autocorrelation/{dataset_id}/{name}", dependencies=[Depends(cookie)])
async def get_autocorrelation(
    dataset_id: str,
    name: str,
    session_data: SessionData = Depends(verifier),
):
    """
    Moran's I / Geary's C per feature of one score table (e.g. `tf_activity_score_ulm`,
    `ligand_receptor_cosine_similarity`, `aucell_scores_genie3`), for the score tables' extra columns.
    Returns {"features": {feature: {moranI, moranI_padj, gearyC, gearyC_padj}}}.
    """
    info = _swarm_info(session_data, dataset_id)
    uns_keys = info.get("keys", {}).get("autocorrelation", {}).get(name) or {
        "moranI": f"{name}_moranI",
        "gearyC": f"{name}_gearyC",
    }
    adata = _load_adata_cached(_resolve_adata_path(session_data, dataset_id))
    features: Dict[str, Dict[str, Optional[float]]] = {}
    for stat, column in (("moranI", "I"), ("gearyC", "C")):
        uns_key = uns_keys.get(stat)
        if not uns_key or uns_key not in adata.uns:
            continue
        table = adata.uns[uns_key]
        table = table if isinstance(table, pd.DataFrame) else pd.DataFrame(table)
        for feature, row in table.iterrows():
            entry = features.setdefault(str(feature), {})
            for out_key, col in ((stat, column), (f"{stat}_padj", "pval_norm_fdr_bh")):
                value = row.get(col)
                entry[out_key] = float(value) if value is not None and pd.notna(value) else None
    return {"features": features}


@app.get("/api/obsm_tables", dependencies=[Depends(cookie)])
async def get_obsm_tables(
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier),
):
    """Return available obsm table names for the selected dataset."""
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
        adata = _load_adata_cached(adata_path)
        obsm_keys = sorted(list(adata.obsm.keys()))
        regulatory_obsm_keys = [k for k in obsm_keys if k.endswith("_genie3") or k.endswith("_sponge")]
        return {
            "dataset_id": dataset_id,
            "obsm_keys": obsm_keys,
            "regulatory_obsm_keys": regulatory_obsm_keys,
        }
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Failed to read obsm keys: {e}")


@app.get("/obs/{column}", dependencies=[Depends(cookie)])
async def get_obs_column(
    column: str,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier)
):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/obs/cell_type?dataset_id=job_123`

    Returns metadata column from obs.

    Args:
        column: Column name (e.g., 'cell_type', 'leiden')
        dataset_id: Optional dataset ID. If provided, uses that dataset's adata.
                   If not provided, falls back to session state.
    """
    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)
    # Same case-insensitive column lookup as /var/{column}; a missing column is a 404, not a KeyError (500).
    try:
        resolved = resolve_column(adata.obs.columns, column)
    except GeneLookupError as err:
        raise _gene_http_error(err)
    if resolved is None:
        raise HTTPException(status_code=404, detail=f"Column '{column}' not found in obs", headers={"X-Error-Code": "column_not_found"})
    return adata.obs[resolved].to_dict()



@app.get("/var/{column}", dependencies=[Depends(cookie)])
async def get_var_column(
    column: str,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier)
):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/var/n_cells?dataset_id=job_123`

    Returns metadata column from var (gene-level metadata).

    Args:
        column: Column name (e.g., 'n_cells', 'mean_counts')
        dataset_id: Optional dataset ID. If provided, uses that dataset's adata.
                   If not provided, falls back to session state.
    """
    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)
    try:
        resolved = resolve_column(adata.var.columns, column)
    except GeneLookupError as err:
        raise _gene_http_error(err)
    if resolved is None:
        raise HTTPException(status_code=404, detail=f"Column '{column}' not found in var", headers={"X-Error-Code": "column_not_found"})
    return adata.var[resolved].to_dict()


@app.get("/api/gene_symbols", dependencies=[Depends(cookie)])
async def get_gene_symbols(
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier),
):
    """Ensembl gene id -> gene symbol for one dataset, derived from its own `var`.

    The frontend loads this once per dataset and uses it to label anything keyed by Ensembl id
    — chiefly the SPONGE side of the UI (ceRNA module dropdowns, network nodes, the global and
    per-spot regulatory score tables), which is Ensembl-keyed throughout while GENIE3 and gene
    expression are symbol-keyed.

    Ids are returned both with and without their version suffix. Datasets whose `var` carries
    no Ensembl ids at all return an empty map, which the frontend treats as "keep showing ids".

    Example: `curl -b cookies.txt http://127.0.0.1:3000/api/gene_symbols?dataset_id=job_123`
    """
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
        symbols = _get_gene_symbol_map(adata_path)
    except Exception as e:
        # A dataset without a resolvable adata simply has no symbols to offer; that is not an
        # error for the caller, which falls back to displaying the raw ids.
        print(f"[gene_symbols] no mapping for dataset_id={dataset_id}: {type(e).__name__}: {e}")
        return {"dataset_id": dataset_id, "symbols": {}, "count": 0}

    return {"dataset_id": dataset_id, "symbols": symbols, "count": len(symbols)}



# @app.get("/obsm/{table}/{column}", dependencies=[Depends(cookie)])
# async def get_obsm_column(
#     table: str, column: str, session_data: SessionData = Depends(verifier)
# ):
#     """
#     Example: `curl -b cookies.txt http://127.0.0.1:3000/obsm/ligand_receptor_cosine_similarity/LGALS9^PTPRC`
#     """
#     obsm_data = session_data.adata.obsm[table]

#     # Special handling for chromvar_spot_scores: convert to DataFrame with motif names
#     if table == "chromvar_spot_scores" and "chromvar_motifs" in session_data.adata.uns:
#         motif_names = list(session_data.adata.uns["chromvar_motifs"])
#         if not isinstance(obsm_data, pd.DataFrame):
#             obsm_data = pd.DataFrame(
#                 obsm_data,
#                 index=session_data.adata.obs_names,
#                 columns=motif_names
#             )

#     return obsm_data[column].to_dict()

@app.get("/obsm/{table}/{column}", dependencies=[Depends(cookie)])
async def get_obsm_column(
    table: str,
    column: str,
    response: Response,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier),
):
    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)

    print(f"[DEBUG] get_obsm_column called with table='{table}', column='{column}', dataset_id='{dataset_id}', adata_path='{adata_path}'")
    # --- ChromVAR special case: column is motif name OR comma-separated motif names ---
    if table == "chromvar_spot_scores":
        try:
            if adata is None:
                raise HTTPException(status_code=500, detail="No adata loaded in session")

            if "chromvar_motifs" not in adata.uns:
                print(f"[DEBUG] Available uns keys: {list(adata.uns.keys())}")
                raise HTTPException(status_code=500, detail="adata.uns['chromvar_motifs'] missing")

            chromvar_motifs = np.asarray(adata.uns["chromvar_motifs"])
            print(f"[DEBUG] chromvar_motifs shape: {chromvar_motifs.shape}, dtype: {chromvar_motifs.dtype}")
            print(f"[DEBUG] First 5 motifs: {chromvar_motifs[:5]}")

            motif_list = column.split(",")  # supports "MA1,MA2,MA3"
            print(f"[DEBUG] Requested motifs: {motif_list}")

            idx = np.where(np.isin(chromvar_motifs, motif_list))[0]
            if idx.size == 0:
                # case-insensitive fallback (exact match stays first); never alters stored names
                wanted = {str(x).strip().lower() for x in motif_list}
                idx = np.array([i for i, v in enumerate(chromvar_motifs) if str(v).lower() in wanted], dtype=int)
            print(f"[DEBUG] Found indices: {idx}, size: {idx.size}")

            if idx.size == 0:
                raise HTTPException(status_code=404, detail=f"No motifs found from: {motif_list}")

            if "chromvar_spot_scores" not in adata.obsm:
                print(f"[DEBUG] Available obsm keys: {list(adata.obsm.keys())}")
                raise HTTPException(status_code=500, detail="chromvar_spot_scores not in adata.obsm")

            X = adata.obsm["chromvar_spot_scores"]
            print(f"[DEBUG] chromvar_spot_scores type: {type(X)}, shape: {X.shape if hasattr(X, 'shape') else 'no shape'}")

            # sum scores across selected motifs
            scores = np.asarray(X[:, idx].sum(axis=1)).ravel()
            print(f"[DEBUG] scores shape: {scores.shape}, dtype: {scores.dtype}")

            return {bc: float(s) for bc, s in zip(adata.obs_names, scores)}
        except HTTPException:
            raise
        except Exception as e:
            print(f"[ERROR] chromvar_spot_scores endpoint failed: {type(e).__name__}: {e}")
            import traceback
            traceback.print_exc()
            raise HTTPException(status_code=500, detail=f"ChromVAR processing failed: {str(e)}")

    # --- default behavior unchanged (tool names are mapped to swarm_nextflow keys) ---
    table = _swarm_obsm_table(_swarm_info(session_data, dataset_id), table, adata)
    if table not in adata.obsm:
        print(f"[ERROR] Table '{table}' not found in adata.obsm")
        print(f"[DEBUG] Available obsm keys: {list(adata.obsm.keys())}")
        raise HTTPException(status_code=404, detail=f"Table '{table}' not found in adata.obsm. Available tables: {', '.join(adata.obsm.keys())}")

    obsm_data = adata.obsm[table]
    if not isinstance(obsm_data, pd.DataFrame):
        obsm_data = pd.DataFrame(obsm_data, index=adata.obs_names)

    try:
        column_key = resolve_column(obsm_data.columns, column)
    except GeneLookupError as err:
        raise _gene_http_error(err)
    if column_key is None:
        print(f"[ERROR] Column '{column}' not found in table '{table}'")
        print(f"[DEBUG] Available columns: {list(obsm_data.columns)}")
        raise HTTPException(status_code=404, detail=f"Column '{column}' not found in table '{table}'. Available columns: {', '.join(obsm_data.columns)}")

    response.headers["X-Gene-Canonical"] = quote(str(column_key), safe="")
    return obsm_data[column_key].to_dict()

@app.get("")

@app.get("/obsm/regulatory_scores/cell/{barcode}", dependencies=[Depends(cookie)])
async def get_obsm_row(
    barcode: str,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier)
):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/obsm/AAACCTCATGAAGTTG-1`
    """
    regulatory_scores = [
    'aucell_scores',
    'spongeeeffects_ssGSEA_scores',
    'spongeeffects_GSVA_scores',
    'viper_scores',
    ]
    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)
    available_scores = adata.obsm.keys()
    available_scores = [score for score in available_scores if score.endswith("_genie3") or score.endswith("_sponge")]

    row_data = {}
    for score in available_scores:
        obsm_data = adata.obsm[score]
        if not isinstance(obsm_data, pd.DataFrame):
            obsm_data = pd.DataFrame(
                obsm_data, index=adata.obs_names
            )
        row_data[score] = obsm_data.loc[barcode].to_dict()
    return row_data



@app.get("/api/download/{file_path:path}", dependencies=[Depends(cookie)])
async def download_file(file_path: str):
    full_path = (BASE_UPLOAD_DIR / file_path).resolve()

    if not full_path.exists() or not full_path.is_file():
        # Fallback 1: check if file_path is an absolute path (leading slash stripped by FastAPI)
        alt = Path("/" + file_path).resolve()
        if alt.exists() and alt.is_file():
            full_path = alt
        elif Path(file_path).is_file():
            full_path = Path(file_path).resolve()
        # Fallback 2: check relative to backend directory (for data/...)
        elif (Path(__file__).resolve().parent / file_path).is_file():
            full_path = (Path(__file__).resolve().parent / file_path).resolve()
        else:
            raise HTTPException(status_code=404, detail=f"File not found: {file_path}")

    return FileResponse(str(full_path))




# @app.get("/api/footprints/{user}/{subdir}")
# async def list_footprints(user: str, subdir: str):
#     job_dir = BASE_UPLOAD_DIR / Path(user) / Path(subdir)

#     if not job_dir.exists() or not job_dir.is_dir():
#         raise HTTPException(status_code=404, detail="Directory not found")

#     files = sorted(
#         f.name for f in job_dir.glob("footprint_*.pdf") if f.is_file()
#     )
#     return files


# @app.get("/api/footprints/{user}/{subdir}/{filename}")
# async def get_footprint(user: str, subdir: str, filename: str):

#     safe_name = Path(filename).name
#     if safe_name != filename:
#         raise HTTPException(status_code=400, detail="Invalid filename")

#     if not safe_name.startswith("footprint_") or not safe_name.endswith(".pdf"):
#         raise HTTPException(status_code=404, detail="File not found")

#     file_path = BASE_UPLOAD_DIR / Path(user) / Path(subdir) / safe_name

#     if file_path.exists() and file_path.is_file():
#         return FileResponse(str(file_path), media_type="application/pdf")

#     raise HTTPException(status_code=404, detail="File not found")


@app.get("/X/{gene}", dependencies=[Depends(cookie)])
async def get_X_by_gene(
    gene: str,
    response: Response,
    dataset_id: Optional[str] = None,
    session_data: SessionData = Depends(verifier)
):
    """
    Example: `curl -b cookies.txt http://127.0.0.1:3000/X/ENSG00000241860`
    """
    adata_path = _resolve_adata_path(session_data, dataset_id)
    adata = _load_adata_cached(adata_path)
    try:
        match = _resolve_gene_match(adata, gene, adata_path)
    except GeneLookupError as err:
        raise _gene_http_error(err)
    expressions = adata[:, match.var_name].X.toarray().flatten().tolist()
    barcodes = adata.obs.index
    # Body stays a bare {barcode: value} map; the matched gene is reported in X-Gene-* headers.
    response.headers.update(_gene_match_headers(match))
    return {barcode: expression for barcode, expression in zip(barcodes, expressions)}


@app.get("/X_stats/{gene}", dependencies=[Depends(cookie)])
async def get_X_stats_by_gene(
    gene: str,
    dataset_ids: Optional[str] = None,
    session_data: SessionData = Depends(verifier),
):
    """
    Return aggregated expression min/max for `gene` across selected visible datasets.

    Query params:
    - dataset_ids: optional comma-separated dataset ids.
      If omitted, all visible datasets for the current user are used.

    Response:
    {
      "gene": "...",
      "dataset_ids": [...],
      "global_min": float,
      "global_max": float,
      "per_dataset": {"dataset_id": {"min": ..., "max": ...}},
      "missing_in": [...]
    }
    """
    requested_gene = (gene or "").strip()
    if not requested_gene:
        raise HTTPException(status_code=400, detail="Gene must not be empty")

    visible_paths = _get_visible_dataset_paths(session_data)
    if not visible_paths:
        raise HTTPException(status_code=404, detail="No visible datasets available")

    selected_ids: List[str]
    if dataset_ids:
        raw_ids = [x.strip() for x in dataset_ids.split(",") if x.strip()]
        selected_ids = [dataset_id for dataset_id in raw_ids if dataset_id in visible_paths]
        if not selected_ids:
            raise HTTPException(
                status_code=404,
                detail="None of the requested dataset_ids are visible/available",
            )
    else:
        selected_ids = list(visible_paths.keys())

    per_dataset: Dict[str, Dict[str, float]] = {}
    missing_in: List[str] = []

    for dataset_id in selected_ids:
        adata_path = visible_paths[dataset_id]
        try:
            stats = _get_cached_or_compute_gene_stats(dataset_id, adata_path, requested_gene)
        except Exception as e:
            print(f"[X_stats] Failed for dataset={dataset_id}, gene={requested_gene}: {e}")
            stats = None

        if stats is None:
            missing_in.append(dataset_id)
        else:
            per_dataset[dataset_id] = stats

    if not per_dataset:
        raise HTTPException(
            status_code=404,
            detail=f"Gene '{requested_gene}' not found in any selected dataset",
        )

    global_min = float(min(v["min"] for v in per_dataset.values()))
    global_max = float(max(v["max"] for v in per_dataset.values()))

    return {
        "gene": requested_gene,
        # Name as the first matching dataset spells it (var['symbol'] when present), one casing to display
        "canonical_gene": next((v["gene"] for v in per_dataset.values() if v.get("gene")), requested_gene),
        "dataset_ids": selected_ids,
        "global_min": global_min,
        "global_max": global_max,
        "per_dataset": per_dataset,
        "missing_in": missing_in,
    }


# ---------------------------------------------------------------------------
# On-demand footprint computation endpoints
# ---------------------------------------------------------------------------

@app.get("/api/motifs", dependencies=[Depends(cookie)])
async def get_available_motifs(
    session_data: SessionData = Depends(verifier),
    dataset_id: Optional[str] = None,
):
    """
    Return the list of chromVAR motif IDs for the current dataset.

    Resolution order:
    1. If dataset_id provided: resolve dataset and return type-appropriate adata path
    2. Active session (session_data.adata_path set via /read_adata) — normal flow.
    3. Builtin fallback handled in _load_adata_cached when None
    """
    print("[DEBUG] get available motifs")
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(
            status_code=400,
            detail="No dataset loaded in session and no dataset_id provided. "
                   "Either call /read_adata or pass ?dataset_id=<id>."
        )

    try:
        adata = _load_adata_cached(adata_path)
        motifs = list(adata.uns.get("chromvar_motifs", []))
        if not motifs:
            # Fallback: check motif_to_tf_csv_path from dataset
            try:
                target_ds_id = dataset_id or session_data.current_dataset_id
                if target_ds_id:
                    ds_dict = _resolve_dataset_dict(session_data, target_ds_id)
                    motif_csv = ds_dict.get("motif_to_tf_csv_path")
                    if motif_csv and Path(motif_csv).exists():
                        import pandas as pd
                        df = pd.read_csv(motif_csv)
                        if "motif_id" in df.columns:
                            motifs = sorted(df["motif_id"].dropna().astype(str).unique().tolist())
            except Exception as ex:
                print(f"[get_available_motifs] Fallback motif_to_tf error: {ex}")
        print(f"[get_available_motifs] Found motifs[0:5]: {motifs[:5]}, total={len(motifs)}, dataset_id={dataset_id}")
        return {"motifs": motifs}
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Failed to load motifs: {e}")


@app.get("/api/cell_types", dependencies=[Depends(cookie)])
async def get_available_cell_types(
    session_data: SessionData = Depends(verifier),
    dataset_id: Optional[str] = None,
):
    """
    Return the unique cell types from the current dataset.

    Resolution order:
    1. If dataset_id provided: resolve dataset and return type-appropriate adata path
    2. Active session (session_data.adata_path set via /read_adata) — normal flow.
    3. Builtin fallback handled in _load_adata_cached when None
    """
    print("[DEBUG] get available cell types")
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(
            status_code=400,
            detail="No dataset loaded in session and no dataset_id provided. "
                   "Either call /read_adata or pass ?dataset_id=<id>."
        )

    print(f"[DEBUG] adata_path = {adata_path}")
    try:
        adata = _load_adata_cached(adata_path)
        # Handle datasets that may not have "cell_type" column (e.g., Xenium without annotation)
        if "cell_type" in adata.obs.columns:
            cell_types = list(adata.obs["cell_type"].unique())
        else:
            cell_types = []
        print(f"[get_available_cell_types] Found cell types: {cell_types}, dataset_id={dataset_id}")

        return {"cell_types": cell_types}
    except subprocess.TimeoutExpired:
        raise HTTPException(status_code=504, detail="Rscript timed out reading cell types")


def _run_streaming_subprocess(cmd: List[str]) -> tuple[int, list[str]]:
    """
    Run cmd, streaming its merged stdout/stderr to our own stdout line-by-line as it
    runs, and return (returncode, output_lines). Blocking end-to-end (Popen creation,
    the stdout read loop, and wait()) — call via asyncio.to_thread so it doesn't stall
    the single asyncio event loop for the whole duration of the R script.
    """
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,  # merge stderr into stdout so both stream together
        text=True,
        bufsize=1,  # line-buffered
    )
    output_lines: list[str] = []
    for line in proc.stdout:  # type: ignore[union-attr]
        print(f"[R] {line}", end="", flush=True)
        output_lines.append(line)
    proc.wait()
    return proc.returncode, output_lines


@app.post("/api/compute_footprint", dependencies=[Depends(cookie)])
async def compute_footprint(
    motif: List[str] = Form(...),
    cluster_by: str = Form("cell_type"),
    dataset_id: Optional[str] = Form(None),
    session_data: SessionData = Depends(verifier),
):
    """
    Trigger on-demand footprint computation for a specific motif.
    Runs compute_additional_footprints.R and returns the new footprint URL.

    Resolution order for adata_path:
    1. If dataset_id provided: resolve dataset and return type-appropriate adata path
    2. Active session (session_data.adata_path set via /read_adata).
    3. Builtin fallback handled in _load_adata_cached when None
    """
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(
            status_code=400,
            detail="No dataset loaded in session and no dataset_id provided. "
                   "Either call /read_adata or pass dataset_id in the form."
        )

    # The job output dir is the directory containing the adata file
    out_dir = Path(adata_path).resolve().parent

    # Validate required files exist before launching R
    spot_rds = out_dir / "spot_obj_footprints.rds"
    dissociated_rds = out_dir / "dissociated_obj_footprints.rds"
    if not spot_rds.exists() or not dissociated_rds.exists():
        raise HTTPException(
            status_code=422,
            detail=(
                "Pre-computed footprint RDS objects not found in the job directory. "
                "The initial pipeline must be run with --footprinting first."
            ),
        )


    import subprocess
    motifs_csv = ",".join(motif)
    cmd = [
        "Rscript", str(Path(__file__).resolve().parent / "calc_multiome_scores/compute_additional_footprints.R"),
        "--outdir", str(out_dir),
        "--motifs", motifs_csv,
        "--cluster_by", cluster_by,
    ]
    print(f"[compute_footprint] Running: {' '.join(cmd)}")
    # Offloaded to a worker thread so this blocking R script (Popen + streaming stdout
    # read + wait) doesn't stall the single asyncio event loop for every other user's
    # request while it runs.
    returncode, output_lines = await asyncio.to_thread(_run_streaming_subprocess, cmd)
    if returncode != 0:
        full_output = "".join(output_lines)
        raise HTTPException(
            status_code=500,
            detail=f"R script failed (exit {returncode}): {full_output[-2000:]}"
        )

    # Collect one result entry per requested motif
    results = []
    all_datasets = dataset_registry.get_all_datasets()
    for single_motif in motif:
        pdf_filename = f"footprint_{single_motif}_{cluster_by}.pdf"
        pdf_path = out_dir / pdf_filename
        if not pdf_path.exists():
            raise HTTPException(status_code=500, detail=f"Expected output {pdf_filename} was not created")

        relative_pdf = str(pdf_path.relative_to(BASE_UPLOAD_DIR.resolve()))
        for category in ("uploaded", "builtin"):
            for ds_id, info in all_datasets.get(category, {}).items():
                if info.get("adata_path") == adata_path:
                    existing = info.get("footprint_list") or []
                    if relative_pdf not in existing:
                        dataset_registry.update_dataset_paths(ds_id, footprint_list=existing + [relative_pdf])
                    break

        results.append({
            "footprint_url": f"/api/download/{relative_pdf}",
            "relative_path": relative_pdf,
            "motif": single_motif,
            "cluster_by": cluster_by,
        })

    return {"results": results}

@app.get(
    "/api/datasets/{dataset_id}/correlation_genes",
    dependencies=[Depends(cookie)]
)
async def search_correlation_genes(
    dataset_id: str,
    q: str = "",
    limit: int = Query(default=20, ge=1, le=100),
    session_data: SessionData = Depends(verifier),
):
    adata_path = _resolve_adata_path(session_data, dataset_id)

    if not adata_path or not Path(adata_path).exists():
        raise HTTPException(
            status_code=404,
            detail="Dataset h5ad file not found"
        )

    adata = _load_adata_cached(adata_path)

    # Genes from the main expression matrix
    genes = set(map(str, adata.var_names))

    # Include genes available in raw expression data
    if adata.raw is not None:
        genes.update(map(str, adata.raw.var_names))

    query = q.strip().lower()

    matches = sorted(
        gene for gene in genes
        if query in gene.lower()
    )

    return {
        "genes": matches[:limit],
        "total": len(matches)
    }

def _correlation_error_response(err: "spatial_correlation.CorrelationError") -> JSONResponse:
    """{"detail": <message>, "error": {"code", "message", ...details}} with the error's HTTP status."""
    return JSONResponse(status_code=err.status, content=err.to_body(), headers={"X-Error-Code": err.code})


@app.get("/api/datasets/{dataset_id}/correlation_features", dependencies=[Depends(cookie)])
async def search_correlation_features(
    dataset_id: str,
    q: str = "",
    category: Optional[str] = None,
    limit: int = Query(default=30, ge=1, le=200),
    session_data: SessionData = Depends(verifier),
):
    """Search every numeric feature of a dataset (genes, TF scores of every method, ChromVAR motifs,
    pathways, cell-type abundances, ligand-receptor scores, obs attributes) by name, for the
    Spatial Correlation tab's "add feature" box."""
    adata_path = _resolve_adata_path(session_data, dataset_id)
    if not adata_path or not Path(adata_path).exists():
        raise HTTPException(status_code=404, detail="Dataset h5ad file not found")
    adata = _load_adata_cached(adata_path)
    return await asyncio.to_thread(spatial_correlation.search_features, adata, q, category, limit)


@app.get("/api/datasets/{dataset_id}/spatial_correlation_matrix", dependencies=[Depends(cookie)])
async def get_spatial_correlation_matrix(
    dataset_id: str,
    genes: Optional[List[str]] = Query(default=None),
    features: Optional[List[str]] = Query(default=None),
    categories: Optional[List[str]] = Query(default=None),
    per_category: int = Query(default=spatial_correlation.DEFAULT_PER_CATEGORY, ge=3, le=spatial_correlation.MAX_PER_CATEGORY),
    session_data: SessionData = Depends(verifier),
):
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(
            status_code=404,
            detail=f"Dataset '{dataset_id}' not found: {e}"
        )

    if not adata_path or not Path(adata_path).exists():
        raise HTTPException(
            status_code=404,
            detail=f"Dataset h5ad file for '{dataset_id}' not found"
        )

    # Limit what the user adds on top of the default selection to avoid oversized requests
    if (len(genes or []) + len(features or [])) > spatial_correlation.MAX_EXTRA_FEATURES:
        raise HTTPException(
            status_code=400,
            detail=f"Maximum {spatial_correlation.MAX_EXTRA_FEATURES} added features allowed"
        )

    adata = _load_adata_cached(adata_path)
    try:
        result = await asyncio.to_thread(
            spatial_correlation.compute_spatial_correlation_matrix, adata, genes, features, categories, per_category)
    except spatial_correlation.CorrelationError as err:
        return _correlation_error_response(err)
    except Exception as e:
        print(f"[spatial_correlation_matrix] {type(e).__name__}: {e}")
        return _correlation_error_response(
            spatial_correlation.CorrelationError("correlation_failed", f"Could not compute the correlation matrix: {e}", 500)
        )
    return JSONResponse(content=result)


@app.get("/api/datasets/{dataset_id}/spatial_correlation_pair", dependencies=[Depends(cookie)])
async def get_spatial_correlation_pair(
    dataset_id: str,
    feature_id_a: str,
    feature_id_b: str,
    # feature_id_b lives on the compare map's dataset when the drawer is correlating across two
    # different datasets, not two properties of one. Without this, feature_id_b was always looked
    # up in `dataset_id` (the main dataset) alone, so a compare-only feature could never resolve
    # and silently came back as a column of zeros.
    dataset_id_b: Optional[str] = None,
    session_data: SessionData = Depends(verifier),
):
    try:
        adata_path = _resolve_adata_path(session_data, dataset_id)
    except HTTPException:
        raise
    except Exception as e:
        raise HTTPException(status_code=404, detail=f"Dataset '{dataset_id}' not found: {e}")

    if not adata_path or not Path(adata_path).exists():
        raise HTTPException(status_code=404, detail=f"Dataset h5ad file for '{dataset_id}' not found")

    adata = _load_adata_cached(adata_path)

    adata_b = adata
    if dataset_id_b and dataset_id_b != dataset_id:
        try:
            adata_path_b = _resolve_adata_path(session_data, dataset_id_b)
        except HTTPException:
            raise
        except Exception as e:
            raise HTTPException(status_code=404, detail=f"Compare dataset '{dataset_id_b}' not found: {e}")

        if not adata_path_b or not Path(adata_path_b).exists():
            raise HTTPException(status_code=404, detail=f"Dataset h5ad file for '{dataset_id_b}' not found")

        adata_b = adata if adata_path_b == adata_path else _load_adata_cached(adata_path_b)

    try:
        result = await asyncio.to_thread(
            spatial_correlation.get_pair_scatter_data, adata, feature_id_a, feature_id_b, adata_b
        )
        return JSONResponse(content=result)
    except spatial_correlation.CorrelationError as err:
        err.details.setdefault("dataset_id", dataset_id_b if err.details.get("side") == "b" and dataset_id_b else dataset_id)
        return _correlation_error_response(err)
    except Exception as e:
        print(f"[spatial_correlation_pair] {type(e).__name__}: {e}")
        return _correlation_error_response(
            spatial_correlation.CorrelationError("correlation_failed", str(e), 400)
        )


if __name__ == "__main__":
    # Autoreload on code changes — dev only (devcontainer.json sets this env
    # var); prod runs the built Docker image without it. uvicorn requires an
    # import string rather than the app object to support reload, and the
    # watched dir is scoped to backend/ so it doesn't also crawl
    # frontend/node_modules, data/, and uploads/ on every reload check.
    reload = os.getenv("UVICORN_RELOAD", "false").lower() == "true"
    uvicorn.run(
        "main:app" if reload else app,
        host="0.0.0.0",
        port=int(os.getenv("SWARM_PORT", "3000")),
        reload=reload,
        reload_dirs=[str(Path(__file__).resolve().parent)] if reload else None,
    )
    # for merit
    # uvicorn.run(app, host="0.0.0.0", port=3005)
