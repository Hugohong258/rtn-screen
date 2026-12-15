"""Optional independent RTNinja panel. Only aggregate results are distributed.

The input files are from Zenodo 16750729 (CC BY-NC-ND 4.0). Check their
terms before use. This downloader only runs when explicitly requested.
"""

import argparse
import io
import re
import struct
import time
import zipfile
import zlib
from pathlib import Path

import numpy as np
import requests

from .benchmark import save_rows
from .cycles import BINS
from .screen import measure

ZIP_NAME = "noise30_1source.zip"
SIZE = 3011418206
URL = "https://zenodo.org/records/16750729/files/" + ZIP_NAME + "?download=1"
API = "https://zenodo.org/api/records/16750729/files/" + ZIP_NAME + "/content"


def get_range(session, a, b):
    """Half-open range; never download the entire archive by accident."""
    if not (0 <= a < b <= SIZE and b - a < 6_000_000):
        raise ValueError("Unexpected archive range")
    pieces = []
    for attempt in range(8):
        try:
            url = (URL, API)[attempt % 2]
            with session.get(
                url,
                headers={"Range": f"bytes={a}-{b - 1}", "Accept-Encoding": "identity"},
                stream=True,
                timeout=(25, 65),
            ) as res:
                if res.status_code in (401, 403):
                    raise PermissionError("Archive access denied")
                if res.status_code == 429:
                    time.sleep(int(res.headers.get("Retry-After", "60")))
                    raise OSError("Rate limited")
                if (
                    res.status_code != 206
                    or res.headers.get("Content-Range") != f"bytes {a}-{b - 1}/{SIZE}"
                ):
                    raise ValueError(f"Range response HTTP {res.status_code}")
                for part in res.iter_content(65_536):
                    if a + len(part) > b:
                        raise ValueError("Oversize response")
                    pieces.append(part)
                    a += len(part)
                if a != b:
                    raise ValueError("Short response")
                return b"".join(pieces)
        except PermissionError:
            raise
        except (OSError, ValueError):
            if a == b:
                return b"".join(pieces)
            if attempt == 7:
                raise
            time.sleep(min(3 * 2**attempt, 45))


def members(cache, session):
    cache.mkdir(parents=True, exist_ok=True)
    p = cache / "central.bin"
    if not p.exists():
        p.write_bytes(get_range(session, SIZE - 1220685, SIZE))
    tail = p.read_bytes()
    if len(tail) != 1220685:
        raise ValueError("Unexpected ZIP index length")
    with zipfile.ZipFile(io.BytesIO(tail)) as z:
        selected = [
            x
            for x in z.infolist()
            if re.fullmatch(r"noise30_1source/mc[0-9]+_n30_dataset\.xlsx", x.filename)
        ]
    if len(selected) != 200:
        raise ValueError(f"Expected 200 single-source files, received {len(selected)}")
    for info in selected:
        info.header_offset += SIZE - len(tail)
    return sorted(selected, key=lambda x: x.header_offset)


def checked(info, b):
    if zlib.crc32(b) != info.CRC or len(b) != info.file_size:
        raise ValueError("Original ZIP member CRC or size mismatch")
    return b


def save_member(folder, info, q):
    name, extra = struct.unpack_from("<HH", q, 26)
    if q[:4] != b"PK\x03\x04" or q[30 : 30 + name] != info.filename.encode("ascii"):
        raise ValueError("Unexpected input")
    start = 30 + name + extra
    if info.compress_type != 8 or not 0 < info.file_size < 5_000_000:
        raise ValueError("Unexpected ZIP format")
    obj = zlib.decompressobj(-15)
    b = obj.decompress(q[start : start + info.compress_size], info.file_size + 1)
    if not obj.eof:
        raise ValueError("Deflate failed")
    dest = folder / Path(info.filename).name
    path = dest.with_suffix(".tmp")
    path.write_bytes(checked(info, b))
    path.replace(dest)


def batches(entries):
    batch = []
    for info in entries:
        if batch and (
            info.header_offset - batch[-1].header_offset - batch[-1].compress_size
            > 1024
            or info.header_offset + info.compress_size - batch[0].header_offset
            > 2_400_000
        ):
            yield batch
            batch = []
        batch.append(info)
    if batch:
        yield batch


def fetch(batch, cache, session):
    a = batch[0].header_offset
    b = batch[-1].header_offset + batch[-1].compress_size + 256
    raw = get_range(session, a, b)
    for x in batch:
        save_member(cache, x, raw[x.header_offset - a :])


def aggregate(y):
    """Exact bin average of a discrete, piecewise constant time series."""
    t = np.linspace(0, len(y), BINS + 1)
    count = np.r_[0.0, np.cumsum(y)]
    return np.diff(np.interp(t, np.arange(len(y) + 1), count)) / (len(y) / BINS)


def columns(payload):
    # Only plain numerical cells of this version of the original study.
    # Reading the XLSX container as data avoids executing macros/formulas.
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        path = "xl/worksheets/sheet1.xml"
        if z.getinfo(path).file_size > 25_000_000:
            raise ValueError("Unexpected XML size")
        xml = z.read(path)
        names = re.findall(rb"<t>([^<]*)</t>", z.read("xl/sharedStrings.xml"))
    if [names[i] for i in (0, 1, 4, 5, 12, 13, 14)] != [
        b"progression",
        b"RTNsignal",
        b"#sources",
        b"source amplitude",
        b"baseline",
        b"noise",
        b"source1 signal",
    ]:
        raise ValueError("Unexpected RTNinja headers")

    def col(letter, n=50000):
        pat = b'<c r="' + letter + rb'(\d+)"><v>([^<]+)</v>'
        items = re.findall(pat, xml)
        if len(items) != n or not all(
            int(k) == j + 2 for j, (k, _) in enumerate(items)
        ):
            raise ValueError((letter, "irregular cells"))
        return np.array([float(t) for _, t in items])

    if col(b"E", 1)[0] != 1 or not np.allclose(np.diff(col(b"A")), 0.02, atol=1e-9):
        raise ValueError("Unexpected activity or time base")
    x = col(b"B")
    truth = col(b"O")
    amplitude = col(b"F", 1)[0]
    if amplitude <= 0 or not np.allclose(x, col(b"M") + col(b"N") + truth, atol=1e-8):
        raise ValueError("Original signal components disagree")
    return x, truth, amplitude


def evaluate_original(payload):
    x, truth, amplitude = columns(payload)
    ev = measure(aggregate(x), locations=True)
    latent = aggregate(truth) / amplitude
    changes = np.flatnonzero(np.diff(latent >= 0.5)) + 1
    d = np.diff(np.r_[0, changes, BINS])
    support = np.sum((d[1:] >= 10) & (d[:-1] >= 10))
    if not len(changes):
        group = "no_visible_crossing"
    elif len(changes) <= 3:
        group = "one_to_three"
    elif support >= 6 and 0.08 <= latent.mean() <= 0.92:
        group = "supported"
    else:
        group = "other"
    hit = ev.decision() == "review"
    aligned = False
    if hit and len(changes):
        aligned = (
            np.sum(np.min(abs(np.subtract.outer(ev.edges, changes)), axis=1) <= 3) >= 3
        )
    return group, hit, bool(aligned), abs(ev.amplitude / amplitude - 1)


def run(folder, dest, download):
    with requests.Session() as session:
        if not download and not (folder / "central.bin").exists():
            raise ValueError(
                "RTNinja data absent. To retrieve the originals, add --download"
            )
        items = members(folder, session)
        todo = [x for x in items if not (folder / Path(x.filename).name).exists()]
        if todo and not download:
            raise ValueError("Missing original files")
        for batch in batches(todo):
            fetch(batch, folder, session)
    rows = []
    for info in items:
        blob = checked(info, (folder / Path(info.filename).name).read_bytes())
        rows.append(evaluate_original(blob))
    counts = []
    for label in ("all", "supported", "one_to_three", "no_visible_crossing", "other"):
        r = [row for row in rows if row[0] == label or label == "all"]
        err = [a for _, h, _, a in r if h]
        counts.append(
            {
                "panel": label,
                "n": len(r),
                "review": len(err),
                "gap_match": sum(a <= 0.20 for a in err),
                "gap_and_time_match": sum(
                    h and aligned and a <= 0.20 for _, h, aligned, a in r
                ),
                "median_relative_error": round(float(np.median(err)), 7) if err else "",
            }
        )
    dest.mkdir(exist_ok=True, parents=True)
    save_rows(dest / "external.csv", counts)
    print(counts)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, default=Path(".external"))
    cli.add_argument(
        "--download", action="store_true", help="fetch selected originals from Zenodo"
    )
    cli.add_argument("--out", type=Path, default=Path("run"))
    args = cli.parse_args()
    run(args.cache, args.out, args.download)
