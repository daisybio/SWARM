"""
Receive swarm_nextflow results uploaded through the web tool (POST /api/upload_pipeline_results).

The pipeline's MERGE_OUTPUTS step writes one self-contained folder per sample and stage,
<outdir>/swarm_outputs/<sample>_<stage>/: the AnnData, hexagons.geojson, extra/ and multiome/
subfolders, and a job_*_config.json whose paths are relative to the folder. A user uploads such
folders either as their files (each with its path relative to the folder they selected) or as one
.zip / .tar / .tar.gz archive. receive() unpacks the upload, checks every folder that holds a
config, and moves each into uploads/ under a new dataset id; main.py then registers them like a
folder recovered from uploads/. Nothing is computed here.
"""
from __future__ import annotations

import json
import shutil
import stat
import tarfile
import tempfile
import time
import zipfile
import zlib
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from typing import BinaryIO, List, Optional, Sequence, Tuple

CONFIG_GLOB = "job_*_config.json"
ARCHIVE_SUFFIXES = (".zip", ".tar", ".tar.gz", ".tgz")
# Inside uploads/, i.e. on the same file system, so a checked folder moves into place with a
# rename. Hidden, so DatasetRegistry.find_config_files does not offer folders still being unpacked.
STAGING_DIR = ".incoming"
# Left free on the uploads volume: an upload must not fill it to the last byte
FREE_SPACE_RESERVE = 512 * 2**20
MAX_CONFIG_BYTES = 16 * 2**20
CHUNK = 4 * 2**20


class UploadError(Exception):
    """A problem with the upload itself. The message is shown to the user; status_code is the HTTP status."""

    def __init__(self, message: str, status_code: int = 400):
        super().__init__(message)
        self.status_code = status_code


@dataclass
class ResultFolder:
    """A result folder of the upload, moved to uploads/<dataset_id>."""

    dataset_id: str
    path: Path
    config_file: Path
    source: str  # where it was in the upload, for messages
    missing_files: List[str] = field(default_factory=list)  # files its config names that the upload lacks


def clear_staging(uploads_dir: Path) -> None:
    """Remove uploads left half-unpacked, e.g. by a restart during an upload."""
    shutil.rmtree(Path(uploads_dir) / STAGING_DIR, ignore_errors=True)


def receive(
    entries: Sequence[Tuple[str, BinaryIO]],
    uploads_dir: Path,
    user_tag: str,
    max_bytes: int,
    max_unpacked_bytes: int,
    max_files: int,
) -> List[ResultFolder]:
    """
    Unpack an upload into a staging folder, check every result folder in it, and move each to
    uploads/job_<ms>_<user_tag>. All or nothing: after an error nothing of the upload is left.

    entries:    (path relative to the folder the user selected, file object) per uploaded file.
                A single entry named like an archive is unpacked instead.
    user_tag:   the sanitised user name; /api/geojson recognises a user's folders by this suffix.
    max_bytes:  limit for the upload as sent; max_unpacked_bytes for what an archive unpacks to.
    """
    uploads_dir = Path(uploads_dir)
    if not entries:
        raise UploadError("No files received.")
    staging_root = uploads_dir / STAGING_DIR
    staging_root.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(dir=staging_root))
    try:
        content = staging / "content"
        content.mkdir()
        archive_name = entries[0][0] if len(entries) == 1 and is_archive(entries[0][0]) else None
        if archive_name:
            fileobj = entries[0][1]
            size = _size(fileobj)
            if size > max_bytes:
                raise UploadError(f"The archive is {_human(size)}; at most {_human(max_bytes)} are accepted.", 413)
            unpack_archive(fileobj, archive_name, content, max_unpacked_bytes, max_files)
        else:
            stage_files(entries, content, max_bytes, max_files)

        checked = []
        for folder in find_result_folders(content):
            source = folder.relative_to(content).as_posix()
            if source == ".":
                source = archive_name or "the upload"
            checked.append((folder, source, *check_result_folder(folder, source)))

        installed: List[ResultFolder] = []
        try:
            for folder, source, config_file, missing in checked:
                target = reserve_dataset_dir(uploads_dir, user_tag)
                try:
                    folder.rename(target)  # replaces the empty placeholder
                except OSError:
                    shutil.rmtree(target, ignore_errors=True)
                    raise
                installed.append(ResultFolder(target.name, target, target / config_file.name, source, missing))
        except BaseException:
            for result in installed:
                shutil.rmtree(result.path, ignore_errors=True)
            raise
        return installed
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def is_archive(name: str) -> bool:
    return name.lower().endswith(ARCHIVE_SUFFIXES)


def clean_relative_path(name: str) -> Optional[PurePosixPath]:
    """
    The relative path an uploaded file or archive member names. None for clutter that is skipped:
    hidden files and folders (.DS_Store, AppleDouble ._ files) and macOS zip metadata (__MACOSX/).
    Raises UploadError for a path that would leave the upload folder.
    """
    if not name or "\x00" in name:
        raise UploadError(f"Invalid file name in the upload: {name!r}")
    normalised = name.replace("\\", "/")
    parts = [part for part in normalised.split("/") if part not in ("", ".")]
    if normalised.startswith("/") or (len(normalised) > 1 and normalised[1] == ":") or ".." in parts or not parts:
        raise UploadError(f"Unsafe path in the upload: {name!r}")
    if any(part.startswith(".") or part == "__MACOSX" for part in parts):
        return None
    return PurePosixPath(*parts)


def stage_files(entries: Sequence[Tuple[str, BinaryIO]], dest: Path, max_bytes: int, max_files: int) -> None:
    """Write uploaded files to dest under their relative paths."""
    if len(entries) > max_files:
        raise UploadError(f"The upload has {len(entries)} files; at most {max_files} are accepted.", 413)
    total = sum(_size(fileobj) for _, fileobj in entries)
    if total > max_bytes:
        raise UploadError(f"The upload is {_human(total)}; at most {_human(max_bytes)} are accepted.", 413)
    _ensure_free_space(dest, total)
    seen = set()
    for name, fileobj in entries:
        rel = clean_relative_path(name)
        if rel is None:
            continue
        if rel in seen:
            raise UploadError(f"{rel} is in the upload twice.")
        seen.add(rel)
        fileobj.seek(0)
        _write_new_file(dest, rel, fileobj)


def unpack_archive(fileobj: BinaryIO, name: str, dest: Path, max_unpacked_bytes: int, max_files: int) -> None:
    """Unpack a .zip or .tar(.gz) archive into dest. Only regular files and folders; links are refused."""
    if name.lower().endswith(".zip"):
        _unpack_zip(fileobj, dest, max_unpacked_bytes, max_files)
    else:
        _unpack_tar(fileobj, dest, max_unpacked_bytes, max_files)


def _unpack_zip(fileobj: BinaryIO, dest: Path, max_unpacked_bytes: int, max_files: int) -> None:
    try:
        archive = zipfile.ZipFile(fileobj)
    except (zipfile.BadZipFile, OSError) as e:
        raise UploadError(f"Not a valid zip archive ({e}).")
    with archive:
        members = [info for info in archive.infolist() if not info.is_dir()]
        _check_unpacked(len(members), sum(info.file_size for info in members), max_unpacked_bytes, max_files)
        _ensure_free_space(dest, sum(info.file_size for info in members))
        for info in members:
            rel = clean_relative_path(info.filename)
            if rel is None:
                continue
            if stat.S_ISLNK(info.external_attr >> 16):
                raise UploadError(f"The archive holds a symbolic link ({info.filename}); archive the files themselves.")
            try:
                # zipfile stops at the declared size and checks the CRC, so the sizes summed above hold
                with archive.open(info) as src:
                    _write_new_file(dest, rel, src)
            except (zipfile.BadZipFile, zlib.error, EOFError, RuntimeError, NotImplementedError) as e:
                raise UploadError(f"Cannot read {info.filename} from the archive ({e}).")


def _unpack_tar(fileobj: BinaryIO, dest: Path, max_unpacked_bytes: int, max_files: int) -> None:
    count = total = 0
    try:
        # Stream mode reads the (possibly gzip-compressed) archive once, front to back
        with tarfile.open(fileobj=fileobj, mode="r|*") as archive:
            for member in archive:
                if member.isdir():
                    continue
                if not member.isfile():
                    kind = "link" if member.issym() or member.islnk() else "special file"
                    raise UploadError(f"The archive holds a {kind} ({member.name}); archive the files themselves.")
                rel = clean_relative_path(member.name)
                if rel is None:
                    continue
                count, total = count + 1, total + member.size
                _check_unpacked(count, total, max_unpacked_bytes, max_files)
                _ensure_free_space(dest, member.size)
                _write_new_file(dest, rel, archive.extractfile(member))
    except (tarfile.TarError, EOFError, zlib.error, OSError) as e:
        raise UploadError(f"Not a valid .tar / .tar.gz archive ({e}).")


def find_result_folders(root: Path) -> List[Path]:
    """The folders under root that hold a job_*_config.json: one dataset each."""
    configs = sorted(root.rglob(CONFIG_GLOB))
    if not configs:
        raise UploadError(
            "The upload holds no SWARM pipeline result. Choose a folder the pipeline wrote to "
            "<outdir>/swarm_outputs/ (one per sample and stage, with a job_..._config.json), "
            "swarm_outputs/ itself, or an archive of them."
        )
    folders = [config.parent for config in configs]
    for folder in folders:
        name = folder.relative_to(root).as_posix()
        if folders.count(folder) > 1:
            raise UploadError(f"{name} holds more than one job_..._config.json.")
        for other in folders:
            if folder in other.parents:
                raise UploadError(
                    f"The result folder {other.relative_to(root).as_posix()} lies inside the result folder {name}; upload them separately."
                )
    return folders


def check_result_folder(folder: Path, source: str) -> Tuple[Path, List[str]]:
    """
    Check a result folder before it is registered: its config was written by the pipeline and
    only names files inside the folder, and the AnnData and hexagons.geojson are there.
    Returns the config file and the files its config names that are missing (reported, not fatal).
    """
    config_file = next(folder.glob(CONFIG_GLOB))
    if config_file.stat().st_size > MAX_CONFIG_BYTES:
        raise UploadError(f"{source}: {config_file.name} is too large for a result config.")
    try:
        config = json.loads(config_file.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError) as e:
        raise UploadError(f"{source}: {config_file.name} is not valid JSON ({e}).")
    if not isinstance(config, dict) or config.get("source") != "swarm_nextflow":
        raise UploadError(
            f"{source}: {config_file.name} was not written by the SWARM pipeline (its \"source\" is not "
            "\"swarm_nextflow\"). Upload the folders the pipeline writes to <outdir>/swarm_outputs/."
        )
    output_files = config.get("output_files") or {}
    if not isinstance(output_files, dict):
        raise UploadError(f"{source}: \"output_files\" in {config_file.name} is not an object.")

    named = []  # (key, path) of every file the config names
    for key, value in output_files.items():
        if key.endswith("_path") and isinstance(value, str):
            named.append((key, value))
        elif key.endswith("_paths") and isinstance(value, dict):
            named.extend((f"{key}.{k}", v) for k, v in value.items() if isinstance(v, str))
        elif key.endswith("_paths") and isinstance(value, list):
            named.extend((key, v) for v in value if isinstance(v, str))
    missing = []
    for key, value in named:
        rel = PurePosixPath(value.replace("\\", "/"))
        if rel.is_absolute() or ".." in rel.parts or (len(value) > 1 and value[1] == ":"):
            raise UploadError(f"{source}: {config_file.name} points {key} outside the folder ({value}).")
        if not (folder / rel).is_file():
            missing.append(value)

    adata = output_files.get("adata_path")
    if not isinstance(adata, str) or adata in missing:
        raise UploadError(f"{source}: the AnnData file {config_file.name} names ({adata}) is not in the upload.")
    if not (folder / "hexagons.geojson").is_file():
        raise UploadError(f"{source}: hexagons.geojson is not in the upload.")
    # Names a subfolder of multiome/GRN_evaluation/initial_upload/
    grn_name = output_files.get("grn_evaluation_name") or config.get("grn_evaluation_name")
    if grn_name is not None and (not isinstance(grn_name, str) or grn_name in (".", "..") or "/" in grn_name or "\\" in grn_name):
        raise UploadError(f"{source}: invalid grn_evaluation_name in {config_file.name}.")
    return config_file, sorted(set(missing))


def reserve_dataset_dir(uploads_dir: Path, user_tag: str) -> Path:
    """Create the empty folder uploads/job_<ms>_<user_tag> for a new dataset and return it."""
    ms = time.time_ns() // 1_000_000
    while True:
        target = Path(uploads_dir) / f"job_{ms}_{user_tag}"
        try:
            target.mkdir()
            return target
        except FileExistsError:
            ms += 1


def _write_new_file(dest: Path, rel: PurePosixPath, src: Optional[BinaryIO]) -> None:
    target = dest.joinpath(*rel.parts)
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        with open(target, "xb") as out:
            if src is not None:
                shutil.copyfileobj(src, out, CHUNK)
    except FileExistsError:
        raise UploadError(f"{rel} is in the upload twice.")
    except OSError as e:
        raise UploadError(f"Cannot store {rel} ({e.strerror or e}).")


def _check_unpacked(count: int, total: int, max_unpacked_bytes: int, max_files: int) -> None:
    if count > max_files:
        raise UploadError(f"The archive holds more than {max_files} files.", 413)
    if total > max_unpacked_bytes:
        raise UploadError(f"The archive unpacks to more than {_human(max_unpacked_bytes)}.", 413)


def _ensure_free_space(path: Path, needed: int) -> None:
    free = shutil.disk_usage(path).free
    if needed + FREE_SPACE_RESERVE > free:
        raise UploadError(
            f"Not enough disk space on the server for this upload ({_human(needed)} needed, {_human(free)} free).", 507
        )


def _size(fileobj: BinaryIO) -> int:
    position = fileobj.tell()
    fileobj.seek(0, 2)
    size = fileobj.tell()
    fileobj.seek(position)
    return size


def _human(n: int) -> str:
    return f"{n / 2**30:.1f} GB" if n >= 2**30 else f"{n / 2**20:.0f} MB"
