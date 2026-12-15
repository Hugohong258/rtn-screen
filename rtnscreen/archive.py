"""Bounded, read-only access to selected members of the open CHIP4 archives."""

import hashlib
import struct
import time
import zlib

SOURCE = "https://repository.tugraz.at/api/records/92dkj-78y77/files/"
ARCHIVES = {
    "CHIP4_0_0Mrad.zip": 2125342324,
    "CHIP4_5_10Mrad.zip": 2006801934,
    "CHIP4_6_50Mrad.zip": 2020492432,
    "CHIP4_7_100Mrad.zip": 1911502453,
    "CHIP4_ANN24.zip": 1917666372,
}


def get_bytes(archive, start, stop, session):
    """Half-open range, rejecting full responses before reading a 2 GB archive."""
    length = ARCHIVES[archive]
    if not 0 <= start < stop <= length or stop - start > 16_000_000:
        raise ValueError("Unexpected byte range")
    headers = {"Range": f"bytes={start}-{stop - 1}", "Accept-Encoding": "identity"}
    for attempt in range(4):
        try:
            with session.get(
                SOURCE + archive + "/content",
                headers=headers,
                timeout=(15, 65),
                stream=True,
            ) as res:
                expected = f"bytes {start}-{stop - 1}/{length}"
                if (
                    res.status_code != 206
                    or res.headers.get("Content-Range") != expected
                ):
                    raise ValueError(
                        f"Expected HTTP Range response, got {res.status_code}"
                    )
                raw = res.content
                if len(raw) != stop - start:
                    raise ValueError("Short HTTP Range response")
                return raw
        except (OSError, ValueError):
            if attempt == 3:
                raise
            time.sleep(2 ** (attempt + 1))


def unpack(row, data):
    n = int(row["size"])
    if not 0 <= n <= 170_000_000 or len(data) != int(row["deflated"]):
        raise ValueError("Unexpected file size")
    if row["method"] == "8":
        obj = zlib.decompressobj(-15)
        raw = obj.decompress(data, n + 1)
        if not obj.eof or obj.unused_data:
            raise ValueError("Invalid deflate member")
    elif row["method"] == "0":
        raw = data
    else:
        raise ValueError("Unknown compression type")
    if len(raw) != n or f"{zlib.crc32(raw):08x}" != row["crc"]:
        raise ValueError("ZIP size or CRC mismatch")
    if row.get("sha256") and hashlib.sha256(raw).hexdigest() != row["sha256"]:
        raise ValueError("Unexpected SHA-256")
    return raw


def batch_members(rows, session):
    """Get one short contiguous span, optionally containing adjacent captures."""
    rows = sorted(rows, key=lambda r: int(r["start"]))
    archive = rows[0]["archive"]
    if any(row["archive"] != archive for row in rows):
        raise ValueError("Mixed archives")
    start = int(rows[0]["start"])
    stop = min(
        ARCHIVES[archive], max(int(r["start"]) + int(r["deflated"]) + 256 for r in rows)
    )
    # A hand-picked noncontiguous set can span more than one bounded range.
    if len(rows) > 1 and stop - start > 16_000_000:
        cut = len(rows) // 2
        yield from batch_members(rows[:cut], session)
        yield from batch_members(rows[cut:], session)
        return
    q = get_bytes(archive, start, stop, session)
    for row in rows:
        a = int(row["start"]) - start
        name_len, extra_len = struct.unpack_from("<HH", q, a + 26)
        if q[a : a + 4] != b"PK\x03\x04" or q[a + 30 : a + 30 + name_len] != row[
            "member"
        ].encode("ascii"):
            raise ValueError("Unexpected ZIP member")
        offset = a + 30 + name_len + extra_len
        yield row, unpack(row, q[offset : offset + int(row["deflated"])])
