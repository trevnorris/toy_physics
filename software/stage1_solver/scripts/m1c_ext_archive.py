"""Pack the 160 checked cloud results, verify extracted bytes, then retire the loose files."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

from m1c_ext_worker import CONTROLS, ROOT, require, sha

FILES = sorted(["sha256sums.txt", *(f"shard_{i:03d}.json" for i in range(160))])
DATA = ROOT / CONTROLS
SCRATCH = ROOT / "_scratch/m1c_ext_phase2"
ARCHIVE = DATA / "shard_results.tar.zst"


def verified_list(directory):
    checks = {}
    for line in (directory / "sha256sums.txt").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        require(re.fullmatch("[0-9a-f]{64}", digest) and name not in checks, "invalid checksum")
        checks[name] = digest
    require(sorted(checks) == FILES[1:], "unexpected shard list")
    out = subprocess.check_output(["sha256sum", "-c", "sha256sums.txt"], cwd=directory, text=True)
    require(sorted(out.splitlines()) == [f"{name}: OK" for name in FILES[1:]], "checksum report")
    return sha(directory / "sha256sums.txt")


def inspect_source(directory):
    require(directory.is_dir() and not directory.is_symlink(), "loose shard directory")
    require({p.name for p in directory.iterdir()} - {".locks"} == set(FILES), "unexpected loose file")
    for name in FILES:
        p = directory / name
        require(p.is_file() and not p.is_symlink(), f"non-regular input {p}")
    locks = directory / ".locks"
    if locks.exists():
        require(locks.is_dir() and not locks.is_symlink(), "lock directory")
        for p in locks.iterdir():
            require(re.fullmatch(r"shard_\d{3}\.lock", p.name) and not p.is_symlink()
                    and p.is_file() and p.stat().st_size == 0, f"nonempty or unexpected lock {p}")
    return verified_list(directory)


def pack(source, work):
    tar_path = work / "normalized.tar"
    with tarfile.open(tar_path, "w", format=tarfile.USTAR_FORMAT) as tar:
        for name in FILES:
            info = tarfile.TarInfo(name)
            info.mode = 0o644
            info.size = (source / name).stat().st_size
            # TarInfo defaults give uid/gid/mtime zero and empty owner names.
            with (source / name).open("rb") as f:
                tar.addfile(info, f)
    target = work / ARCHIVE.name
    subprocess.run(["zstd", "-q", "-T1", "-19", str(tar_path), "-o", str(target)], check=True)
    return target


def unpack_check(archive, work):
    extracted = work / "extracted"
    extracted.mkdir()
    restored_tar = work / "restored.tar"
    subprocess.run(["zstd", "-q", "-d", str(archive), "-o", str(restored_tar)], check=True)
    with tarfile.open(restored_tar, "r:") as tar:
        require(tar.getnames() == FILES, "archive member set or order")
        for info in tar:
            require(info.isfile() and (info.uid, info.gid, info.mtime, info.mode) == (0, 0, 0, 0o644)
                    and not info.uname and not info.gname, f"archive metadata {info.name}")
            with tar.extractfile(info) as src, (extracted / info.name).open("xb") as dst:
                shutil.copyfileobj(src, dst)
    return verified_list(extracted)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    SCRATCH.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=SCRATCH) as tmp:
        work = Path(tmp)
        source = DATA / "shard_results"
        if args.verify_only:
            digest = unpack_check(ARCHIVE, work)
        else:
            digest = inspect_source(source)
            candidate = pack(source, work)
            require(unpack_check(candidate, work) == digest, "round-trip checksum list")
            archive_digest = sha(candidate)
            if ARCHIVE.exists():
                require(sha(ARCHIVE) == archive_digest, "existing archive differs")
            else:
                os.replace(candidate, ARCHIVE)
            # Check the installed archive before removing any original.
            require(sha(ARCHIVE) == archive_digest, "archive installation")
            require(inspect_source(source) == digest, "loose files changed during archival")
            for name in FILES:
                (source / name).unlink()
            locks = source / ".locks"
            if locks.exists():
                for lock in locks.iterdir():
                    lock.unlink()
                locks.rmdir()
            source.rmdir()
        print(f"160/160 extracted shard hashes OK. Unified list {digest}. Archive {sha(ARCHIVE)}.")


if __name__ == "__main__":
    main()
