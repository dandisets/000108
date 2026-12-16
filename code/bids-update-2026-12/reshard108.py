"""Reshard one 000108 Zarr v2 / OME-Zarr 0.4 asset to Zarr v3 / OME-Zarr 0.6.

Layout: one shard per multiscale level (shard = level shape rounded up to the
inner chunk, per axis); inner chunks = the source chunks. The source chunks
are blosc frames, which the v3 blosc codec decodes as they are, so their
compressed bytes are copied into the shard verbatim: no decode, no re-encode,
lossless by construction. Every chunk is checked against its S3 ETag (MD5)
when it is downloaded, and again after the shard is sealed, by reading the
bytes back from disk through the shard index.

Writes OUT (the .ome.zarr) and OUT.reshard.json (provenance and checks).
Restart-safe per level: a sealed shard is kept, a .partial one is redone.

usage: python -I reshard108.py ZARR_ID OUT [--workers 64] [--sample 64]
"""
import argparse
import hashlib
import json
import os
import platform
import random
import sys
import time
import threading
import xml.etree.ElementTree as ET
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import quote

import crc32c
import numcodecs
import numpy as np
import requests
from requests.adapters import HTTPAdapter

API = "https://api.dandiarchive.org/api"
BUCKET = "https://dandiarchive.s3.amazonaws.com"
UA = {"User-Agent": "dandi-reshard/0.1"}
MAX_U64 = np.uint64(2**64 - 1)
SHUFFLE = {0: "noshuffle", 1: "shuffle", 2: "bitshuffle", -1: "shuffle"}


_tls = threading.local()


def _session():
    s = getattr(_tls, "s", None)
    if s is None:
        s = _tls.s = requests.Session()
        s.headers.update(UA)
        s.mount("https://", HTTPAdapter(pool_connections=4, pool_maxsize=4))
    return s


def get(url, tries=6):
    """GET with a keep-alive session per thread; None on 404."""
    for i in range(tries):
        try:
            r = _session().get(url, timeout=120)
            if r.status_code == 200:
                return r.content
            if r.status_code == 404:
                return None
            if r.status_code < 500 and r.status_code not in (408, 429):
                r.raise_for_status()
        except (requests.ConnectionError, requests.Timeout):
            pass
        time.sleep(min(30, 2 ** i))
    raise RuntimeError(f"failed after {tries} tries: {url}")


def getj(url):
    b = get(url)
    return None if b is None else json.loads(b)


def list_prefix(prefix):
    """{key_suffix: (size, etag)} for all objects under prefix (public S3 list)."""
    ns = "{http://s3.amazonaws.com/doc/2006-03-01/}"
    out, token = {}, None
    while True:
        url = f"{BUCKET}/?list-type=2&prefix={quote(prefix)}&max-keys=1000"
        if token:
            url += "&continuation-token=" + quote(token)
        root = ET.fromstring(get(url))
        for c in root.iter(ns + "Contents"):
            k = c.find(ns + "Key").text[len(prefix):]
            out[k] = (int(c.find(ns + "Size").text), c.find(ns + "ETag").text.strip('"'))
        if root.find(ns + "IsTruncated").text != "true":
            return out
        token = root.find(ns + "NextContinuationToken").text


def v3_array_meta(za, shard):
    if za.get("filters") or za.get("order", "C") != "C":
        raise SystemExit(f"unsupported v2 array (filters/order): {za}")
    comp = za["compressor"]
    if comp is None or comp["id"] != "blosc":
        raise SystemExit(f"byte copy needs blosc chunks, got {comp}")
    dt = np.dtype(za["dtype"])
    endian = "big" if dt.byteorder == ">" else "little"
    shape, chunk = za["shape"], za["chunks"]
    fill = za.get("fill_value")
    return {
        "zarr_format": 3,
        "node_type": "array",
        "shape": shape,
        "data_type": dt.newbyteorder("=").name,
        "chunk_grid": {"name": "regular", "configuration": {"chunk_shape": shard}},
        "chunk_key_encoding": {"name": "default", "configuration": {"separator": "/"}},
        "fill_value": 0 if fill is None else fill,
        "codecs": [{
            "name": "sharding_indexed",
            "configuration": {
                "chunk_shape": chunk,
                "codecs": [
                    {"name": "bytes", "configuration": {"endian": endian}},
                    {"name": "blosc", "configuration": {
                        "typesize": dt.itemsize, "cname": comp["cname"],
                        "clevel": comp["clevel"], "shuffle": SHUFFLE[comp["shuffle"]],
                        "blocksize": comp.get("blocksize", 0)}},
                ],
                "index_codecs": [{"name": "bytes", "configuration": {"endian": "little"}},
                                 {"name": "crc32c"}],
                "index_location": "end",
            }}],
        "attributes": {},
    }


def ome06(attrs04):
    """OME-Zarr 0.4 group attrs -> 0.6 (RFC-5) 'ome' attrs. Transforms kept as given."""
    ms_out = []
    for ms in attrs04["multiscales"]:
        cs = "physical"
        dsets = []
        for d in ms["datasets"]:
            cts = d["coordinateTransformations"]
            body = {"input": {"path": d["path"]}, "output": {"name": cs}}
            if len(cts) == 1:
                t = dict(cts[0]); t.update(body)
            else:
                t = {"type": "sequence", **body,
                     "transformations": [dict(c) for c in cts]}
            dsets.append({"path": d["path"], "coordinateTransformations": [t]})
        m = {"name": ms.get("name", ""), "coordinateSystems": [{"name": cs, "axes": ms["axes"]}],
             "datasets": dsets}
        for k in ("type", "metadata"):
            if k in ms:
                m[k] = ms[k]
        if "coordinateTransformations" in ms:
            raise SystemExit("multiscale-level transforms not handled")
        ms_out.append(m)
    ome = {"version": "0.6", "multiscales": ms_out}
    fixes = []
    for k, v in attrs04.items():
        if k not in ("multiscales",):
            ome[k] = json.loads(json.dumps(v))  # e.g. omero
    for ch in ome.get("omero", {}).get("channels", []):
        w = ch.get("window", {})
        for new, old in (("start", "min"), ("end", "max")):
            if new not in w and old in w:
                w[new] = w[old]
                fixes.append(f"omero window.{new} := {old}")
    ome.get("omero", {}).pop("version", None)
    return ome, sorted(set(fixes))


def add_transforms_from_sidecar(attrs, levels, sidecar_path):
    """For stores without usable transforms (NGFF 0.2, or a placeholder 1,1,1
    scale): take them from the image's corrected BIDS sidecar (a local file).

    Level-0 scale and translation come from ChunkTransformationMatrix (z, y, x),
    or PixelSize (X, Y, Z) with zero translation; units from PixelSizeUnits.
    Level i's scale is level 0's times 2**i (checked against the shapes); the
    translation is level 0's, then fix_level_translations offsets coarser levels.
    Nothing is assumed: a missing value stops the conversion.
    """
    if not sidecar_path or not os.path.exists(sidecar_path):
        raise SystemExit(f"store needs transforms from its sidecar, none at {sidecar_path}")
    sc = json.load(open(sidecar_path))
    unit = {"um": "micrometer", "mm": "millimeter", "nm": "nanometer"}.get(sc.get("PixelSizeUnits"))
    if unit is None:
        raise SystemExit(f"{sidecar_path}: no PixelSizeUnits; cannot place the image")
    m = sc.get("ChunkTransformationMatrix") or sc.get("ChunkTransformMatrix")
    if m is not None:
        m = np.asarray(m, float)
        axis = sc.get("ChunkTransformationMatrixAxis") or sc.get("ChunkTransformMatrixAxis") or ["Z", "Y", "X"]
        assert axis == ["Z", "Y", "X"], axis
        assert np.allclose(m[:3, :3], np.diag(np.diag(m[:3, :3]))), "non-diagonal matrix"
        s0, t0, src = [float(v) for v in np.diag(m)[:3]], [float(v) for v in m[:3, 3]], "ChunkTransformationMatrix"
    elif sc.get("PixelSize"):
        s0, t0, src = [float(v) for v in sc["PixelSize"][::-1]], [0.0, 0.0, 0.0], "PixelSize"
    else:
        raise SystemExit(f"{sidecar_path}: no ChunkTransformationMatrix or PixelSize")
    ms = attrs["multiscales"][0]
    ms["axes"] = [{"name": "t", "type": "time", "unit": "second"}, {"name": "c", "type": "channel"}] + [
        {"name": n, "type": "space", "unit": unit} for n in "zyx"]
    sh0 = levels[0][1]["shape"]
    for lv, (d, (_, za)) in enumerate(zip(ms["datasets"], levels)):
        for a, b in zip(sh0[2:], za["shape"][2:]):
            if not (b in (a // 2 ** lv, -(-a // 2 ** lv)) or (a < 2 ** lv and b == 1)):
                raise SystemExit(f"level {lv}: shapes {za['shape']} are not a halving of {sh0}")
        d["coordinateTransformations"] = [
            {"type": "scale", "scale": [1.0, 1.0] + [x * 2 ** lv for x in s0]},
            {"type": "translation", "translation": [0.0, 0.0] + t0}]
    return {"sidecar": sidecar_path, "from": src, "unit": unit, "scale0": s0, "translation0": t0}


def needs_sidecar_transforms(attrs):
    ds = attrs["multiscales"][0]["datasets"][0]
    cts = ds.get("coordinateTransformations")
    if not cts:
        return "no transforms (NGFF 0.2)"
    sc = next((c["scale"] for c in cts if c["type"] == "scale"), None)
    if sc and all(abs(v - 1.0) < 1e-12 for v in sc[2:]):
        return "placeholder scale 1,1,1"
    return None


def fix_level_translations(attrs):
    """Keep each level's voxel blocks where they sit in level 0.

    The source pyramids are 2x2x2 block means aligned at the corner (checked
    against the data), and OME places a voxel's origin at its center, so level
    i (factor f per axis) needs translation t0 + (f - 1) / 2 * s0. The source
    stores repeat t0 at every level.
    """
    ms = attrs["multiscales"][0]
    ds = ms["datasets"]
    get = lambda d, k: next((c[k] for c in d["coordinateTransformations"] if c["type"] == k), None)
    s0, t0 = get(ds[0], "scale"), get(ds[0], "translation") or [0.0] * len(get(ds[0], "scale"))
    changed = 0
    for d in ds[1:]:
        si, ti = get(d, "scale"), get(d, "translation")
        if ti is None or not np.allclose(ti, t0):
            continue  # already offset (or no translation): leave as given
        new = [t + (a / b - 1) / 2 * b for t, a, b in zip(t0, si, s0)]
        for c in d["coordinateTransformations"]:
            if c["type"] == "translation":
                c["translation"] = new
        changed += 1
    return [f"level translations := t0 + (f-1)/2*s0 ({changed} levels)"] if changed else []


def choose_shard(za, chunks, cap):
    """Shard shape for one level: the whole level if it fits under `cap` bytes,
    else a regular split along the last axis sized from the actual chunk sizes."""
    chunk, shape = za["chunks"], za["shape"]
    G = [-(-n // c) for n, c in zip(shape, chunk)]
    idx_bytes = lambda k: int(np.prod(G[:-1])) * k * 16 + 4
    total = sum(v[1] for v in chunks.values())
    full = [g * c for g, c in zip(G, chunk)]
    if cap is None or total + idx_bytes(G[-1]) <= cap:
        return full
    col = np.zeros(G[-1], dtype=np.int64)
    for i, v in chunks.items():
        col[i[-1]] += v[1]
    k = max(1, min(G[-1], int(G[-1] * cap / total)))
    while k > 0:
        win = max(int(col[j:j + k].sum()) for j in range(0, G[-1], k))
        if win + idx_bytes(k) <= cap:
            break
        k -= 1
    if k == 0:
        raise SystemExit("one chunk column exceeds the shard cap; split another axis")
    return full[:-1] + [k * chunk[-1]]


def copy_level(zid, path, za, out_root, workers, log, cap=None):
    t0 = time.time()
    objs = list_prefix(f"zarr/{zid}/{path}/")
    sep = za.get("dimension_separator", ".")
    chunks = {}
    for k, (size, etag) in objs.items():
        if k.startswith("."):
            continue
        idx = tuple(int(i) for i in k.split(sep))
        chunks[idx] = (k, size, etag)
    shard = choose_shard(za, chunks, cap)
    meta = v3_array_meta(za, shard)
    lvl = os.path.join(out_root, path)
    os.makedirs(lvl, exist_ok=True)
    json.dump(meta, open(os.path.join(lvl, "zarr.json"), "w"), indent=2)
    nd = len(za["shape"])
    grid = tuple(s // c for s, c in zip(shard, za["chunks"]))  # chunks per shard
    kx = grid[-1]
    nshards = -(-za["shape"][-1] // shard[-1])
    for sh in range(1, nd - 1):
        assert shard[sh] >= za["shape"][sh], "only the last axis is split"
    shard_paths = [os.path.join(lvl, "c", *(["0"] * (nd - 1)), str(j)) for j in range(nshards)]
    rec = {"path": path, "shape": za["shape"], "chunks": za["chunks"], "shard": shard,
           "grid": grid, "nshards": nshards,
           "src_objects": len(objs), "src_chunks": len(chunks),
           "src_chunk_bytes": sum(v[1] for v in chunks.values()),
           "list_s": round(time.time() - t0, 1)}
    by_shard = [{} for _ in range(nshards)]
    for i, v in chunks.items():
        j = i[-1] // kx
        by_shard[j][i[:-1] + (i[-1] - j * kx,)] = (i, v)
    if all(os.path.exists(p) for p in shard_paths):
        log(f"level {path}: {nshards} sealed shard(s) exist, verifying only")
        rec["copied"] = "kept"
        return rec, chunks, shard_paths, grid, by_shard
    md5_bad, total, t1 = [], 0, time.time()
    base = f"{BUCKET}/zarr/{zid}/{path}/"

    def fetch(item):
        li, (i, (k, size, etag)) = item
        b = get(base + k)
        if b is None or len(b) != size:
            raise RuntimeError(f"chunk {k}: missing or size mismatch")
        if "-" not in etag and hashlib.md5(b).hexdigest() != etag:
            b = get(base + k)  # one retry on a bad body
            if hashlib.md5(b).hexdigest() != etag:
                md5_bad.append(k)
        return li, b

    n = 0
    with ThreadPoolExecutor(workers) as pool:
        for j, sp in enumerate(shard_paths):
            if os.path.exists(sp):
                continue
            os.makedirs(os.path.dirname(sp), exist_ok=True)
            index = np.full(grid + (2,), MAX_U64, dtype="<u8")
            offset = 0
            with open(sp + ".partial", "wb") as fh:
                q, it = deque(), iter(sorted(by_shard[j].items()))
                for item in it:
                    q.append(pool.submit(fetch, item))
                    if len(q) >= 4 * workers:
                        break
                while q:
                    li, b = q.popleft().result()
                    fh.write(b)
                    index[li] = (offset, len(b))
                    offset += len(b)
                    n += 1
                    nxt = next(it, None)
                    if nxt is not None:
                        q.append(pool.submit(fetch, nxt))
                    if n % 20000 == 0:
                        el = time.time() - t1
                        log(f"level {path}: {n}/{len(chunks)} chunks, {(total+offset)/1e9:.2f} GB, {(total+offset)/1e6/el:.0f} MB/s")
                ib = index.tobytes()
                fh.write(ib)
                fh.write(np.uint32(crc32c.crc32c(ib)).tobytes())
            if md5_bad:
                raise SystemExit(f"level {path}: {len(md5_bad)} chunks failed MD5, e.g. {md5_bad[:3]}")
            os.replace(sp + ".partial", sp)
            total += offset
    el = time.time() - t1
    sizes = [os.path.getsize(p) for p in shard_paths]
    rec.update(copied=n, copy_s=round(el, 1), copy_MBps=round(total / 1e6 / max(el, 1e-9), 1),
               shard_bytes_max=max(sizes), shard_bytes_total=sum(sizes))
    log(f"level {path}: copied {n} chunks into {nshards} shard(s) in {el:.0f}s (max shard {max(sizes)/2**30:.2f} GiB)")
    return rec, chunks, shard_paths, grid, by_shard


def verify_readback(shard_paths, grid, by_shard, rec, cap=None):
    """Read every chunk back through each sealed shard's index; MD5 vs S3 ETag."""
    t0 = time.time()
    n_idx = int(np.prod(grid)) * 2
    bad = present_total = 0
    for sp, members in zip(shard_paths, by_shard):
        size = os.path.getsize(sp)
        if cap is not None and size > cap:
            raise SystemExit(f"{sp}: {size} bytes exceeds cap {cap}")
        with open(sp, "rb") as fh:
            fh.seek(size - (n_idx * 8 + 4))
            ib = fh.read(n_idx * 8)
            crc = np.frombuffer(fh.read(4), "<u4")[0]
            assert crc == crc32c.crc32c(ib), f"index crc32c mismatch in {sp}"
            index = np.frombuffer(ib, "<u8").reshape(grid + (2,))
            present = int((index[..., 0] != MAX_U64).sum())
            assert present == len(members), (sp, present, len(members))
            present_total += present
            for li, (i, (k, sz, etag)) in members.items():
                off, nb = (int(v) for v in index[li])
                if nb != sz:
                    bad += 1
                    continue
                if "-" in etag:
                    continue
                fh.seek(off)
                if hashlib.md5(fh.read(nb)).hexdigest() != etag:
                    bad += 1
    rec.update(readback_md5_bad=bad, readback_chunks=present_total, readback_s=round(time.time() - t0, 1))
    if bad:
        raise SystemExit(f"level {rec['path']}: {bad} chunks failed read-back")


def verify_decoded(zid, out, levels, nsample, rec_levels):
    """Decode sample chunks via zarr-python (v3, sharded) and via the source bytes."""
    import zarr
    g = zarr.open_group(out, mode="r")
    rng = random.Random(0)
    for (path, za), rec in zip(levels, rec_levels):
        arr = g[path]
        chunks = rec.pop("_chunks")
        keys = sorted(chunks)
        pick = keys if len(keys) <= nsample else rng.sample(keys, nsample)
        dt, cs = np.dtype(za["dtype"]), za["chunks"]
        codec = numcodecs.get_codec(za["compressor"])
        bad = 0
        for i in pick:
            k = chunks[i][0]
            src = np.frombuffer(codec.decode(get(f"{BUCKET}/zarr/{zid}/{path}/{k}")), dt).reshape(cs)
            sl = tuple(slice(j * c, min((j + 1) * c, s)) for j, c, s in zip(i, cs, za["shape"]))
            got = arr[sl]
            if not np.array_equal(got, src[tuple(slice(0, s.stop - s.start) for s in sl)]):
                bad += 1
        rec.update(decoded_checked=len(pick), decoded_bad=bad)
        if bad:
            raise SystemExit(f"level {path}: {bad}/{len(pick)} decoded chunks differ")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("zarr_id")
    ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--sample", type=int, default=64)
    ap.add_argument("--sidecar", help="corrected BIDS sidecar of this image (used when the store lacks transforms)")
    ap.add_argument("--max-shard-bytes", type=int, default=5_000_000_000,
                    help="cap per shard file (released dandi-cli refuses Zarr files over 5 GiB); 0 = one shard per level")
    a = ap.parse_args()
    cap = a.max_shard_bytes or None
    t0 = time.time()
    log = lambda m: print(f"[{time.time()-t0:7.0f}s] {m}", flush=True)
    zinfo = getj(f"{API}/zarr/{a.zarr_id}/")
    attrs = getj(f"{BUCKET}/zarr/{a.zarr_id}/.zattrs")
    os.makedirs(a.out, exist_ok=True)
    report = {"zarr_id": a.zarr_id, "args": vars(a), "source": zinfo, "src_attrs": attrs,
              "tools": {"python": platform.python_version(), "numpy": np.__version__,
                        "numcodecs": numcodecs.__version__}, "levels": []}
    levels = [(d["path"], getj(f"{BUCKET}/zarr/{a.zarr_id}/{d['path']}/.zarray"))
              for d in attrs["multiscales"][0]["datasets"]]
    for path, za in levels:
        rec, chunks, sp, grid, by_shard = copy_level(a.zarr_id, path, za, a.out, a.workers, log, cap)
        verify_readback(sp, grid, by_shard, rec, cap)
        rec["_chunks"] = chunks
        report["levels"].append(rec)
        log(f"level {path}: read-back ok")
    why = needs_sidecar_transforms(attrs)
    if why:
        report["transforms_derived"] = add_transforms_from_sidecar(attrs, levels, a.sidecar)
        report["transforms_derived"]["why"] = why
        log(f"transforms derived from sidecar: {report['transforms_derived']}")
    tfix = fix_level_translations(attrs)
    ome, fixes = ome06(attrs)
    report["metadata_fixes"] = tfix + fixes
    report["max_shard_bytes"] = cap
    group = {"zarr_format": 3, "node_type": "group", "attributes": {"ome": ome}}
    json.dump(group, open(os.path.join(a.out, "zarr.json"), "w"), indent=2)
    import zarr
    report["tools"]["zarr"] = zarr.__version__
    verify_decoded(a.zarr_id, a.out, levels, a.sample, report["levels"])
    log("decoded samples ok")
    import yaozarrs
    report["tools"]["yaozarrs"] = yaozarrs.__version__
    try:
        yaozarrs.validate_zarr_store(a.out)
        report["yaozarrs"] = "valid"
    except Exception as e:
        report["yaozarrs"] = f"INVALID: {e}"[:4000]
    nfiles = sum(len(f) for _, _, f in os.walk(a.out))
    nbytes = sum(os.path.getsize(os.path.join(r, x)) for r, _, f in os.walk(a.out) for x in f)
    report.update(out_files=nfiles, out_bytes=nbytes, wall_s=round(time.time() - t0, 1))
    json.dump(report, open(a.out.rstrip("/") + ".reshard.json", "w"), indent=1)
    log(f"done: {zinfo['file_count']} -> {nfiles} files, {zinfo['size']} -> {nbytes} bytes; yaozarrs {report['yaozarrs'][:200]}")


if __name__ == "__main__":
    main()
