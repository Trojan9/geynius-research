"""Fetching, verifying and loading the Human-GEM genome-scale metabolic model.

The model files are not committed to the repository (``data/raw`` is git-ignored).
:func:`fetch_human_gem` downloads the pinned release listed in
``geynius_flux/data/human_gem_manifest.json`` and checks every file against its
SHA-256. :func:`load_model` reads the SBML with COBRApy, switches the solver to
the open HiGHS solver and caches a pickled copy so worker processes start in
about a second instead of ~40 s.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import pickle
import urllib.request
from importlib import resources
from pathlib import Path

import cobra

log = logging.getLogger(__name__)

#: Human-GEM generic human cell biomass reaction ("Generic human cell biomass reaction").
HUMAN_GEM_BIOMASS = "MAR13082"

#: optlang interface name for HiGHS. In optlang >= 1.8 HiGHS is exposed through the
#: "hybrid" interface (HiGHS for LP/MILP, OSQP only for QP, which we never use).
HIGHS_SOLVER = "hybrid"

#: Default model directory: ``$GEYNIUS_DATA/raw/models/human-gem-v2.1.1`` (Colab: Drive),
#: else ``./data/raw/models/human-gem-v2.1.1``.
DEFAULT_MODEL_DIR = Path(os.environ.get("GEYNIUS_DATA", "data")).expanduser() / "raw/models/human-gem-v2.1.1"


def manifest() -> dict:
    """Return the pinned Human-GEM manifest (version, URLs, SHA-256, model facts)."""
    text = resources.files("geynius_flux").joinpath("data/human_gem_manifest.json").read_text()
    return json.loads(text)


def sha256sum(path: str | os.PathLike, chunk: int = 1 << 20) -> str:
    """SHA-256 hex digest of a file, streamed in 1 MiB chunks."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def fetch_human_gem(dest: str | os.PathLike = DEFAULT_MODEL_DIR, overwrite: bool = False) -> Path:
    """Download the pinned Human-GEM release into ``dest`` and verify SHA-256 sums.

    Files that already exist with the right checksum are skipped. A checksum
    mismatch raises ``ValueError`` (the upstream file changed or the download was
    truncated). Returns the destination directory.
    """
    dest = Path(dest)
    man = manifest()
    for name, meta in man["files"].items():
        target = dest / name
        if target.exists() and not overwrite and sha256sum(target) == meta["sha256"]:
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        tmp = target.with_suffix(target.suffix + ".part")
        log.info("downloading %s", meta["url"])
        urllib.request.urlretrieve(meta["url"], tmp)  # noqa: S310 (pinned https URL)
        digest = sha256sum(tmp)
        if digest != meta["sha256"]:
            tmp.unlink(missing_ok=True)
            raise ValueError(f"checksum mismatch for {name}: {digest} != {meta['sha256']}")
        os.replace(tmp, target)
    (dest / "VERSION.json").write_text(
        json.dumps({k: man[k] for k in ("name", "version", "tag", "repository", "retrieved")}, indent=2)
    )
    return dest


def verify_human_gem(model_dir: str | os.PathLike = DEFAULT_MODEL_DIR) -> dict[str, bool]:
    """Return ``{file: checksum_ok}`` for every file in the manifest."""
    model_dir = Path(model_dir)
    out = {}
    for name, meta in manifest()["files"].items():
        p = model_dir / name
        out[name] = p.exists() and sha256sum(p) == meta["sha256"]
    return out


def set_highs(model: cobra.Model) -> cobra.Model:
    """Switch a COBRApy model to the HiGHS solver (optlang 'hybrid' interface)."""
    model.solver = HIGHS_SOLVER
    model.solver.configuration.verbosity = 0
    return model


def load_model(
    path: str | os.PathLike | None = None,
    cache: str | os.PathLike | None = "auto",
    solver: str = HIGHS_SOLVER,
) -> cobra.Model:
    """Load a COBRApy model (SBML ``.xml``, ``.yml``, ``.json`` or a ``.pkl`` cache).

    Parameters
    ----------
    path:
        Model file. Defaults to the pinned Human-GEM SBML under
        ``data/raw/models/human-gem-v2.1.1``.
    cache:
        ``"auto"`` stores ``<path>.<solver>.pkl`` next to the SBML and reuses it when
        it is newer than the SBML. ``None`` disables caching; any other value is
        an explicit pickle path.
    solver:
        optlang interface name; default HiGHS (``"hybrid"``).
    """
    path = Path(path) if path is not None else DEFAULT_MODEL_DIR / "Human-GEM.xml"
    if path.suffix == ".pkl":
        with open(path, "rb") as fh:
            return pickle.load(fh)
    cache_path = None
    if cache == "auto":
        cache_path = path.with_name(f"{path.name}.{solver}.pkl")
    elif cache is not None:
        cache_path = Path(cache)
    if cache_path is not None and cache_path.exists() and cache_path.stat().st_mtime >= path.stat().st_mtime:
        with open(cache_path, "rb") as fh:
            return pickle.load(fh)
    suffix = path.suffix.lower()
    if suffix in (".xml", ".sbml"):
        model = cobra.io.read_sbml_model(str(path))
    elif suffix in (".yml", ".yaml"):
        model = cobra.io.load_yaml_model(str(path))
    elif suffix == ".json":
        model = cobra.io.load_json_model(str(path))
    else:
        raise ValueError(f"unsupported model format: {path}")
    model.solver = solver
    model.solver.configuration.verbosity = 0
    if cache_path is not None:
        tmp = cache_path.with_suffix(".pkl.part")
        with open(tmp, "wb") as fh:
            pickle.dump(model, fh, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, cache_path)
    return model


def biomass_reaction(model: cobra.Model, preferred: str = HUMAN_GEM_BIOMASS) -> str:
    """Return the biomass reaction ID: ``preferred`` if present, else the current objective."""
    if preferred in model.reactions:
        return preferred
    rxns = [r.id for r in model.reactions if r.objective_coefficient != 0]
    if len(rxns) != 1:
        raise ValueError("cannot identify a single biomass/objective reaction")
    return rxns[0]
