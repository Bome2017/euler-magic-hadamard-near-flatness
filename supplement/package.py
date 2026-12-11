"""Build the version 1.0.0 source supplement from its explicit list of publication files."""
import argparse
from hashlib import sha256
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
from zipfile import ZIP_STORED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parents[1]
NAME = "hadamard-euler-supplement-v1.0.0"
ZIP_NAME = NAME + ".zip"
NESTED_MANIFEST = "SHA256SUMS"


def archive_inputs():
    files = (ROOT / "supplement/FILES.txt").read_text(encoding="utf-8").splitlines()
    if sorted(set(files)) != files:
        raise ValueError("FILES.txt must contain unique paths in sorted order")
    generated = {NESTED_MANIFEST, "supplement/" + ZIP_NAME, "supplement/" + ZIP_NAME + ".sha256"}
    result = {}
    for name in files:
        path = PurePosixPath(name)
        if (not path.parts or path.is_absolute() or str(path) != name or name in generated or
                any(part.startswith(".") for part in path.parts) or "\\" in name or not name.isprintable()):
            raise ValueError(f"Unexpected publication path {name!r}")
        source = ROOT / path
        if not source.is_file() or source.resolve() != source:
            raise ValueError(f"Missing file or symbolic link {name!r}")
        result[name] = source.read_bytes()
    return result


def add_member(archive, name, data):
    info = ZipInfo(NAME + "/" + name, date_time=(2026, 12, 11, 0, 0, 0))
    info.create_system = 3
    info.external_attr = 0o100644 << 16
    archive.writestr(info, data, compress_type=ZIP_STORED)


def build(output_directory):
    members = archive_inputs()
    manifest = "".join(f"{sha256(data).hexdigest()}  {name}\n" for name, data in members.items())
    members[NESTED_MANIFEST] = manifest.encode("utf-8")
    output_directory.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_directory) as temporary:
        zip_path = Path(temporary) / ZIP_NAME
        with ZipFile(zip_path, "w") as archive:
            for name in sorted(members):
                add_member(archive, name, members[name])
        with ZipFile(zip_path) as archive:
            if archive.testzip() is not None:
                raise ValueError("ZIP integrity check failed")
        digest = sha256(zip_path.read_bytes()).hexdigest()
        sidecar = zip_path.with_suffix(".zip.sha256")
        line = f"{digest}  {ZIP_NAME}\n"
        sidecar.write_bytes(line.encode("ascii"))
        zip_path.replace(output_directory / ZIP_NAME)
        sidecar.replace(output_directory / sidecar.name)
    print(f"{len(members) - 1} payload files and {NESTED_MANIFEST}\n{line}", end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "supplement",
                        help="destination for the ZIP and its single-file SHA-256 sidecar")
    build(parser.parse_args().output_dir)
