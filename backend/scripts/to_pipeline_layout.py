#!/usr/bin/env python3
"""
Give a built-in dataset folder the format of a swarm_nextflow result folder, in place.

The SWARM tool and its upload take one dataset format: the folder the pipeline writes to
<outdir>/swarm_outputs/<sample>_<stage>/, described by job_<sample>_<stage>_config.json
("source": "swarm_nextflow", paths relative to the folder) next to the AnnData and
hexagons.geojson. This turns a hand-built folder (a config.json, or no config at all) into that
format, so the same folder is a built-in dataset in backend/data/ and can be uploaded.

What changes:
  * job_<sample>_<stage>_config.json is written in the pipeline's format. Alias, description,
    organism, dataset type, the multiome / tangram settings and every path of the old config carry
    over; "converted" records that the folder was converted here, not computed by the pipeline.
  * The old config and backups (*.bak*, *.pre-*) move to <parent>/_backups/<folder>/.
Nothing is deleted, and the data files keep their names (scripts and notes read them by name),
so the tool reads the same files as before. A folder already in the format is left alone.

usage:
  python3 backend/scripts/to_pipeline_layout.py backend/data/brca_visium_m5 [--dry-run]
  python3 backend/scripts/to_pipeline_layout.py backend/data/brca_visium --alias "BRCA (Visium)" \\
      --description "..." --organism "Homo sapiens"
--sample defaults to the folder name, --stage to "dissociated" (the pipeline's stage of measured
expression, shown as "measured"); --alias, --description and --organism replace the old config's.
A folder holding several datasets (several configs) has to be split into one folder each first.
"""
import argparse
import json
import re
import shutil
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pipeline_upload  # noqa: E402  (the upload's own check of a result folder)

BACKUP = re.compile(r"\.bak|\.pre[-_]")
SPECIES = {
    "human": "Homo sapiens", "homo sapiens": "Homo sapiens", "hsapiens": "Homo sapiens",
    "mouse": "Mus musculus", "mus musculus": "Mus musculus", "mmusculus": "Mus musculus",
}
# Network files of the tool's network views in hand-built folders (main.py infers the same names)
NETWORK_STEMS = {
    "genie_network_path": ("genie_network_filt", "genie_network_filtered_st", "genie"),
    "sponge_network_path": ("sponge_network_smaller", "sponge_network_filtered_st", "sponge"),
}


def fail(message: str) -> None:
    sys.exit(f"✗ {message}")


def is_backup(path: Path) -> bool:
    return bool(BACKUP.search(path.name))


def species(value):
    """The sample sheet's spelling of the organism ("Homo sapiens"), as the pipeline writes it."""
    if not value:
        return None
    return SPECIES.get(str(value).strip().lower(), value)


def relative(folder: Path, value: str, key: str) -> str:
    """A path of the old config as a path relative to the folder (it must be inside it)."""
    path = Path(value)
    path = path if path.is_absolute() else folder / path
    if not path.exists() and (folder / path.name).exists():
        path = folder / path.name  # absolute path from where the folder was made
    try:
        return path.resolve().relative_to(folder.resolve()).as_posix()
    except ValueError:
        fail(f"{key} of the old config is outside {folder}: {value}")


def find_file(folder: Path, stems, suffixes) -> Path | None:
    """First file named <stem><suffix> (in order), else the first matching *<stem>*<suffix>."""
    for stem in stems:
        for suffix in suffixes:
            if (folder / f"{stem}{suffix}").is_file():
                return folder / f"{stem}{suffix}"
    for stem in stems:
        for suffix in suffixes:
            found = sorted(p for p in folder.glob(f"*{stem}*{suffix}") if p.is_file() and not is_backup(p))
            if found:
                return found[0]
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("folder", type=Path, help="dataset folder, e.g. backend/data/brca_visium_m5")
    parser.add_argument("--sample", help="sample name (default: the folder name)")
    parser.add_argument("--stage", default="dissociated", help="pipeline stage (default: dissociated, i.e. measured)")
    parser.add_argument("--alias", help="label in the dataset menu (default: the old config's)")
    parser.add_argument("--description", help="default: the old config's")
    parser.add_argument("--organism", help='e.g. "Homo sapiens" (default: the old config\'s)')
    parser.add_argument("--dry-run", action="store_true", help="only print what would change")
    args = parser.parse_args()

    folder = args.folder
    if not folder.is_dir():
        fail(f"{folder} is not a folder")

    configs = sorted(p for p in folder.glob("*config*.json") if p.is_file() and not is_backup(p))
    for config_file in configs:
        try:
            if json.loads(config_file.read_text()).get("source") == "swarm_nextflow":
                print(f"✓ {folder} is a pipeline result folder already ({config_file.name}); nothing to do")
                return
        except ValueError:
            fail(f"{config_file} is not valid JSON")
    if len(configs) > 1:
        fail(f"{folder} holds several dataset configs ({', '.join(p.name for p in configs)}): "
             "split it into one folder per config first")
    old_file = configs[0] if configs else None
    old = json.loads(old_file.read_text()) if old_file else {}
    old_output_files = old.get("output_files") or {}
    old_paths = {
        key: relative(folder, value, key)
        for key, value in old_output_files.items()
        if key.endswith("_path") and isinstance(value, str) and value
    }
    # Groups of files ({name: path} or [paths]), e.g. the differential motif activity tables
    old_groups = {}
    for key, value in old_output_files.items():
        if key.endswith("_paths") and isinstance(value, dict) and value:
            old_groups[key] = {k: relative(folder, v, f"{key}.{k}") for k, v in value.items() if isinstance(v, str)}
        elif key.endswith("_paths") and isinstance(value, list) and value:
            old_groups[key] = [relative(folder, v, key) for v in value if isinstance(v, str)]

    # The AnnData: the old config's, else adata.h5ad, else the h5ad with scores (as main.py infers it)
    if "adata_path" in old_paths:
        adata = old_paths.pop("adata_path")
    else:
        candidates = [folder / "adata.h5ad"] + sorted(folder.glob("*scores*.h5ad")) + sorted(folder.glob("*.h5ad"))
        found = next((p for p in candidates if p.is_file() and not is_backup(p)), None)
        if found is None:
            fail(f"no AnnData (.h5ad) in {folder}")
        adata = found.name
    if not (folder / adata).is_file():
        fail(f"the AnnData {adata} is missing in {folder}")

    # hexagons.geojson: the pipeline's name (a legacy upload's map is renamed to it)
    geojson = folder / "hexagons.geojson"
    renames = []
    if not geojson.is_file():
        legacy = old_paths.get("geojson_path")
        if not legacy or not (folder / legacy).is_file():
            fail(f"no hexagons.geojson in {folder}")
        renames.append((folder / legacy, geojson))
    old_paths.pop("geojson_path", None)

    # The networks of the tool's network views, where no config names them
    for key, stems in NETWORK_STEMS.items():
        if key not in old_paths:
            found = find_file(folder, stems, (".parquet", ".csv"))
            if found is not None:
                old_paths[key] = found.name

    sample = args.sample or folder.resolve().name
    stage = args.stage
    output_files = {
        # Same object under every key the tool may resolve for this dataset type, as the pipeline writes it
        "adata_path": adata,
        "adata_st_scores_path": old_paths.pop("adata_st_scores_path", adata),
        "xenium_grid_adata_path": old_paths.pop("xenium_grid_adata_path", adata),
        "geojson_path": "hexagons.geojson",
        "genie_subnets_path": None,
        "sponge_subnets_path": None,
        "genie_genesets_path": None,
        "sponge_genesets_path": None,
        "motif_to_tf_csv_path": None,
        "diff_motif_activity_csv_paths": None,
        "footprint_pdf_paths": None,
    }
    # Every other file of the old config, e.g. the networks (the pipeline writes subnets instead)
    output_files.update(old_paths)
    output_files.update(old_groups)

    dataset = old.get("dataset") or "Visium"
    config = {
        "dataset": dataset,
        "dataset_id": f"{sample}_{stage}",
        "alias": args.alias or old.get("alias") or f"{sample} ({'measured' if stage == 'dissociated' else stage})",
        "description": args.description or old.get("description"),
        "source": "swarm_nextflow",
        "sample": sample,
        "st_stage": stage,
        "st_type": old.get("st_type") or ("xenium" if dataset.lower() == "xenium" else "10x_visium"),
        "organism": species(args.organism or old.get("organism")),
        "tangram": old.get("tangram") or {"use": False},
        "multiome": old.get("multiome") or {"use": False},
        "grn_evaluation_name": old.get("grn_evaluation_name"),
        "scores": old.get("scores") or {"chromVar": False, "differential_motif_activity": False, "footprinting": False},
        "chromVar": old.get("chromVar") or {"differential_motif_activity": False},
        "output_files": output_files,
        # The data keep the tool's own names, so no key maps to the pipeline's
        "keys": old.get("keys") or {"obsm": {}, "autocorrelation": {}},
    }
    if config["description"] is None:
        del config["description"]
    # Other settings of the old config carry over as they are
    config.update({key: value for key, value in old.items() if key not in config and key != "output_files"})
    config["converted"] = {
        "by": "backend/scripts/to_pipeline_layout.py",
        "from": old_file.name if old_file else "the folder's files (no config)",
        "on": date.today().isoformat(),
    }

    config_name = f"job_{re.sub(r'[^A-Za-z0-9._-]+', '_', sample)}_{stage}_config.json"
    backups = folder.parent / "_backups" / folder.resolve().name
    moves = ([old_file] if old_file else []) + sorted(p for p in folder.iterdir() if p.is_file() and is_backup(p))
    for path in moves:
        if (backups / path.name).exists():
            fail(f"{backups / path.name} exists already; move it away first")

    print(f"{folder}:")
    print(f"  write {config_name}")
    for src, dst in renames:
        print(f"  rename {src.name} -> {dst.name}")
    for path in moves:
        print(f"  move {path.name} -> {backups}/")
    if args.dry_run:
        print(json.dumps(config, indent=2))
        return

    for src, dst in renames:
        src.rename(dst)
    if moves:
        backups.mkdir(parents=True, exist_ok=True)
        for path in moves:
            shutil.move(str(path), str(backups / path.name))
    (folder / config_name).write_text(json.dumps(config, indent=2) + "\n")

    # The upload's own check: the folder can now be uploaded as it is
    _, missing = pipeline_upload.check_result_folder(folder, folder.name)
    if missing:
        fail(f"{config_name} names files that are missing: {', '.join(missing)}")
    print(f"✓ {folder} has the pipeline's format; the upload accepts it")


if __name__ == "__main__":
    main()
