"""Plan and stage the BIDS fixes for dandiset 000108 (local only; nothing is uploaded).

Reads the review tree (all small files + metadata-only zarr stubs) and the
zarr inventory, and writes OUT/000108 with corrected small files, renamed
paths, and zarr stubs under the new names (for validation only), plus:
  OUT/renames.tsv          old path -> new path, for every asset that moves
  OUT/missing_values.tsv   values no file in the dataset provides (not filled)
  OUT/sidecar_sources.tsv  per sidecar: where each added value came from
  OUT/plan.json            counts

Rules (no invented numbers):
  * sidecar values are kept; keys renamed to current BIDS; numeric strings
    parsed ("2x" -> 2);
  * a missing sample-level value is copied only from sidecars of the same
    subject and sample when they all agree (antibodies: same stain);
  * PixelSize / PixelSizeUnits for files without them come from the store's
    own OME-Zarr level-0 scale and axis units; SampleStaining from the stain
    entity in the filename;
  * chunk-specific values (ChunkTransformationMatrix, FieldOfView) are never
    copied.

usage: python -I bidsfix108.py REVIEW_TREE INVENTORY_DIR OUT_DIR
"""
import csv, datetime, json, os, re, shutil, sys, collections

SRC, INV, OUT = sys.argv[1:4]
DS = os.path.join(OUT, "000108")
TODAY = datetime.date.today().isoformat()

assets = json.load(open(os.path.join(INV, "assets.json")))
inv = {json.loads(l)["path"]: json.loads(l) for l in open(os.path.join(INV, "zarr_inventory.jsonl"))}

SAMPLE_KEYS = ["BodyPart", "BodyPartDetails", "BodyPartDetailsOntology", "SampleEnvironment",
               "SampleEmbedding", "SampleFixation", "Pathology", "SampleExtractionProtocol",
               "SampleExtractionInstitution", "InstitutionName", "InstitutionAddress",
               "InstitutionalDepartmentName", "StationName", "Immersion", "Magnification",
               "NumericalAperture", "SliceThickness"]
STAIN_KEYS = ["SamplePrimaryAntibody", "SampleSecondaryAntibody"]
CHUNK_KEYS = ["ChunkTransformationMatrix", "ChunkTransformationMatrixAxis", "FieldOfView"]
RENAME_KEYS = {"ChunkTransformMatrix": "ChunkTransformationMatrix",
               "ChunkTransformMatrixAxis": "ChunkTransformationMatrixAxis",
               "Environment": "SampleEnvironment"}
ENV_VALUES = {"exvivo": "ex vivo", "invivo": "in vivo", "invitro": "in vitro"}


def ent(name, key):
    m = re.search(rf"(?:^|_){key}-([^_/]+)", name)
    return m.group(1) if m else None


# ------------------------------------------------------------------ renames
sample_renames = {}  # (subject, old label) -> new label


def new_path(p):
    d, b = os.path.split(p)
    m = re.search(r"_sample-(.+?)_(stain|acq|run|chunk|photo)", b)
    if m and not re.fullmatch(r"[A-Za-z0-9]+", m.group(1)):
        old = m.group(1)
        stain = ent(b, "stain")
        base, _, suf = old.partition("_")
        if stain and suf == stain:
            new = base  # suffix repeats the stain entity: same physical sample
        else:
            new = re.sub(r"[^A-Za-z0-9]", "", old)
        sample_renames[(p.split("/")[0], old)] = new
        b = b.replace(f"_sample-{old}_", f"_sample-{new}_")
    parts = d.split("/")
    ses_dir = next((x for x in parts if x.startswith("ses-")), None)
    if ses_dir and b.startswith("sub-") and "_ses-" not in b:  # file in ses dir without ses entity
        sub = b.split("_", 1)
        b = f"{sub[0]}_{ses_dir}_{sub[1]}"
    return os.path.join(d, b)


import hashlib
md5 = lambda p: hashlib.md5(open(os.path.join(SRC, p), "rb").read()).hexdigest()
renames, deletions = {}, {}
photos = [a["path"] for a in assets if a["path"].endswith("_photo.jpg")]
for a in assets:
    np_ = new_path(a["path"])
    if np_ == a["path"]:
        continue
    b = os.path.basename(a["path"])
    if b.endswith("_photo.jpg") and "_ses-" not in b:
        # misplaced photo: drop it if a correctly named copy of the same sample exists
        twin = [q for q in photos if q != a["path"] and "_ses-" in os.path.basename(q)
                and q.split("/")[0] == a["path"].split("/")[0]
                and ent(os.path.basename(q), "sample") == ent(b, "sample") and md5(q) == md5(a["path"])]
        if twin:
            deletions[a["path"]] = twin[0]
            continue
    renames[a["path"]] = np_
newpaths = [renames.get(a["path"], a["path"]) for a in assets if a["path"] not in deletions]
dups = [p for p, n in collections.Counter(newpaths).items() if n > 1]
assert not dups, f"rename collisions: {dups[:5]}"


# ------------------------------------------------------------------ sidecars
def norm_sidecar(s):
    s = dict(s)
    for o, n in RENAME_KEYS.items():
        if o in s:
            s[n] = s.pop(o)
    if isinstance(s.get("SampleEnvironment"), str):
        s["SampleEnvironment"] = ENV_VALUES.get(s["SampleEnvironment"].replace(" ", "").lower(), s["SampleEnvironment"])
    for k in ("NumericalAperture", "SliceThickness"):
        if isinstance(s.get(k), str):
            s[k] = float(s[k])
            if s[k].is_integer():
                s[k] = int(s[k])
    if isinstance(s.get("Magnification"), str):
        m = re.fullmatch(r"\s*([0-9.]+)\s*[xX]?\s*", s["Magnification"])
        if m:
            v = float(m.group(1))
            s["Magnification"] = int(v) if v.is_integer() else v
    return s


zarrs = sorted(p for p in inv)
side = {}
for z in zarrs:
    j = os.path.join(SRC, z[: -len(".ome.zarr")] + ".json")
    side[z] = norm_sidecar(json.load(open(j))) if os.path.exists(j) else None

group = collections.defaultdict(list)
group_ss = collections.defaultdict(list)
for z in zarrs:
    group_ss[(z.split("/")[0], ent(os.path.basename(z), "sample"))].append(z)
for z in zarrs:
    b = os.path.basename(z)
    group[(z.split("/")[0], ent(b, "ses"), ent(b, "sample"))].append(z)


def zattrs_pixel(z):
    r = inv[z]
    if not r["levels"] or not r["attrs"]:
        return None, None
    ms = r["attrs"]["multiscales"][0]
    ct = ms["datasets"][0].get("coordinateTransformations")
    if not ct:
        return None, None
    zyx = next(c["scale"] for c in ct if c["type"] == "scale")[2:]
    if all(abs(v - 1.0) < 1e-12 for v in zyx):
        return None, None  # placeholder scale (see the 6 stores with 1,1,1)
    units = {a.get("unit") for a in ms.get("axes", [])[2:]}
    return [float(v) for v in zyx[::-1]], ("um" if units == {"micrometer"} else None)


sources = []  # (sidecar path, key, value, source)
missing = collections.defaultdict(list)
out_side = {}
for z in zarrs:
    if "illum_corr" in z:
        continue
    b = os.path.basename(z)
    sub, ses, smp = z.split("/")[0], ent(b, "ses"), ent(b, "sample")
    stain = ent(b, "stain")
    s = dict(side[z]) if side[z] else {}
    created = side[z] is None
    sibs = [side[x] for x in group_ss[(sub, smp)] if side[x] and x != z]
    for k in SAMPLE_KEYS:
        if k not in s:
            vals = {json.dumps(x[k]) for x in sibs if k in x}
            if len(vals) == 1:
                s[k] = json.loads(vals.pop()); sources.append((z, k, s[k], "sidecars of the same subject and sample (all agree)"))
    for k in STAIN_KEYS:
        if k not in s:
            vals = {json.dumps(x[k]) for x in sibs if k in x and x.get("SampleStaining") == stain}
            if len(vals) == 1:
                s[k] = json.loads(vals.pop()); sources.append((z, k, s[k], "same sample+stain sidecars"))
    px, unit = zattrs_pixel(z)
    if "PixelSize" not in s and px:
        s["PixelSize"] = px; sources.append((z, "PixelSize", px, "OME-Zarr level-0 scale (z,y,x reversed to X,Y,Z)"))
    if "PixelSizeUnits" not in s and "PixelSize" in s and unit and px and \
            all(abs(a - b) < 1e-3 for a, b in zip(px, s["PixelSize"])):
        s["PixelSizeUnits"] = unit; sources.append((z, "PixelSizeUnits", unit, "OME-Zarr axis units"))
    if "PixelSizeUnits" not in s and "PixelSize" in s:
        # same subject+sample stores with this exact pixel size and known units
        ev = set()
        for x in group_ss[(sub, smp)]:
            if x == z:
                continue
            xpx, xu = zattrs_pixel(x)
            if xu and xpx and all(abs(a - b) < 1e-3 for a, b in zip(xpx, s["PixelSize"])):
                ev.add(xu)
        if len(ev) == 1:
            s["PixelSizeUnits"] = ev.pop()
            sources.append((z, "PixelSizeUnits", s["PixelSizeUnits"], "OME-Zarr units of same-sample stores with the same pixel size"))
    if "SampleStaining" not in s and stain:
        s["SampleStaining"] = stain; sources.append((z, "SampleStaining", stain, "stain entity in filename"))
    for k in ["PixelSize", "PixelSizeUnits", "NumericalAperture", "Magnification", "SliceThickness",
              "Immersion", "SampleEnvironment", "SampleStaining", "ChunkTransformationMatrix", "FieldOfView"]:
        if k not in s:
            missing[k].append(z)
    out_side[renames.get(z, z)[: -len(".ome.zarr")] + ".json"] = (s, created, z)

# values seen anywhere in the dataset, offered (not applied) for the gaps
seen = collections.defaultdict(collections.Counter)
for s in side.values():
    for k, v in (s or {}).items():
        if k in ("NumericalAperture", "Magnification", "SliceThickness", "Immersion", "SampleEnvironment", "StationName"):
            seen[k][json.dumps(v)] += 1

# ------------------------------------------------------------------ write tree
if os.path.exists(DS):
    shutil.rmtree(DS)
os.makedirs(DS)
for a in assets:
    p = a["path"]
    if p in ("dataset_description.json", "samples.tsv") or p.endswith("_sessions.tsv"):
        continue
    if p.endswith(".json") and p[: -len(".json")] + ".ome.zarr" in inv:
        continue  # sidecars are rewritten below
    if p in deletions:
        continue
    dst = os.path.join(DS, renames.get(p, p))
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    src = os.path.join(SRC, p)
    if a.get("zarr"):
        shutil.copytree(src, dst)  # metadata-only stub
    else:
        os.link(src, dst)
for p, (s, created, z) in out_side.items():
    os.makedirs(os.path.dirname(os.path.join(DS, p)), exist_ok=True)
    json.dump(s, open(os.path.join(DS, p), "w"), indent=2)

subjects = sorted({z.split("/")[0] for z in zarrs})
samples = sorted({(z.split("/")[0], ent(os.path.basename(renames.get(z, z)), "sample")) for z in zarrs})
orig = {(s, n): o for (s, o), n in sample_renames.items()}
with open(os.path.join(DS, "participants.tsv"), "w") as f:
    f.write("participant_id\n" + "".join(f"{s}\n" for s in subjects))
with open(os.path.join(DS, "samples.tsv"), "w") as f:
    f.write("sample_id\tparticipant_id\tsample_type\tsource_sample_labels\n")
    for sub, smp in samples:
        olds = sorted(o for (s, o), n in sample_renames.items() if s == sub and n == smp)
        f.write(f"sample-{smp}\t{sub}\ttissue\t{','.join(olds) if olds else 'n/a'}\n")
json.dump({"sample_type": {"Description": "Type of sample, from the BIDS sample_type list."},
           "source_sample_labels": {"Description": "Sample labels used in this dataset before "
                                    "2026-12 (with the stain appended); removed because BIDS labels "
                                    "may not contain underscores. n/a when unchanged."}},
          open(os.path.join(DS, "samples.json"), "w"), indent=2)
# sessions.tsv: prefix sample labels; describe the extra columns
for a in assets:
    if a["path"].endswith("_sessions.tsv"):
        rows = list(csv.reader(open(os.path.join(SRC, a["path"])), delimiter="\t"))
        h = rows[0]
        if "sample" in h:
            i = h.index("sample")
            for r in rows[1:]:
                if r[i] and r[i] != "n/a" and not r[i].startswith("sample-"):
                    r[i] = f"sample-{r[i]}"
        dst = os.path.join(DS, a["path"])
        with open(dst, "w") as f:
            for r in rows:
                f.write("\t".join(r) + "\n")
        json.dump({"sample": {"Description": "Sample imaged in this session (sample_id in samples.tsv)."},
                   "stains": {"Description": "Comma-separated stains imaged in this session (stain entity labels)."}},
                  open(dst[: -len(".tsv")] + ".json", "w"), indent=2)

dd = {
    "Name": "Light sheet imaging of the human brain",
    "BIDSVersion": "1.11.2",
    "DatasetType": "raw",
    "License": "CC-BY-4.0",
    # author list of the paper describing these data (Park et al., Science 2024), in paper order
    "Authors": ["Juhyuk Park", "Ji Wang", "Webster Guan", "Lars A. Gjesteby", "Dylan Pollack",
                "Lee Kamentsky", "Nicholas B. Evans", "Jeff Stirman", "Xinyi Gu", "Chuanxi Zhao",
                "Slayton Marx", "Minyoung E. Kim", "Seo Woo Choi", "Michael Snyder", "David Chavez",
                "Clover Su-Arcaro", "Yuxuan Tian", "Chang Sin Park", "Qiangge Zhang", "Dae Hee Yun",
                "Mira Moukheiber", "Guoping Feng", "X. William Yang", "C. Dirk Keene", "Patrick R. Hof",
                "Satrajit S. Ghosh", "Matthew P. Frosch", "Laura J. Brattain", "Kwanghun Chung"],
    "Funding": ["NIH"],
    "ReferencesAndLinks": ["doi:10.1126/science.adh9979",
                           "https://dandiarchive.org/dandiset/000108",
                           "https://biccn.github.io/Quarterly_Submission_Receipts/000108-dashboard.html"],
}
json.dump(dd, open(os.path.join(DS, "dataset_description.json"), "w"), indent=2)
illum = sorted(renames.get(z, z) for z in zarrs if "illum_corr" in z)
open(os.path.join(DS, ".bidsignore"), "w").write("dandiset.yaml\n*_illum_corr.ome.zarr\n")
open(os.path.join(DS, "README.md"), "w").write(f"""# Light sheet imaging of the human brain

This dataset contains images of 1 mm sections of human brain tissue showing nuclei,
NeuN+ cells and blood vessels. Each tissue section was first SHIELD-processed for
protein protection and delipidated to clear the tissue. The tissues were stained with
YOYO1 (nuclei), anti-NeuN antibody (with Rhodamine Red-X secondary antibody) and
Lectin (blood vessel) for 8 days in total and then optically cleared using ExPROTOS
(a refractive matching solution). The samples were imaged using light sheet microscopy
at a resolution of ~2.5 um x 3.6 um x 2.5 um. Each slab was imaged using multiple
stacks (`chunk-` entity). Offset transforms (`ChunkTransformationMatrix` in the
sidecars, and the OME-Zarr coordinate transformations) place each stack within its slab.

Archive: https://dandiarchive.org/dandiset/000108

## Layout

`sub-<label>/ses-<label>/micr/sub-<label>_ses-<label>_sample-<label>_stain-<label>_run-<index>_chunk-<index>_SPIM.ome.zarr`,
with a JSON sidecar per image and a photo of each sample (`_photo.jpg`).
Images are OME-Zarr multiscale pyramids; each level is the 2x2x2 block mean of the
previous one.

## Illumination-corrected images (`_illum_corr`)

{len(illum)} images of `sub-MITU01h3`, session `ses-20220219h16m37s36`, sample
`sample-12`, stain `NN` (chunks 1-{len(illum)}) also exist as `..._SPIM_illum_corr.ome.zarr`:
illumination-corrected versions of the `..._SPIM.ome.zarr` image with the same
entities (same array shape). They are kept for reference and listed in `.bidsignore`,
since `illum_corr` is not a BIDS suffix. The correction method is not recorded in the
files.

## Known gaps

Some sidecar values are not available anywhere in the dataset; see `CHANGES` for the
list. Values were never filled in by assumption.
""")

# ------------------------------------------------------------------ reports
with open(os.path.join(OUT, "renames.tsv"), "w") as f:
    f.write("old_path\tnew_path\n" + "".join(f"{o}\t{n}\n" for o, n in sorted(renames.items())))
with open(os.path.join(OUT, "deletions.tsv"), "w") as f:
    f.write("deleted_path\tidentical_to\n" + "".join(f"{o}\t{n}\n" for o, n in sorted(deletions.items())))
with open(os.path.join(OUT, "sidecar_sources.tsv"), "w") as f:
    f.write("zarr_path\tkey\tvalue\tsource\n" + "".join(f"{z}\t{k}\t{json.dumps(v)}\t{src}\n" for z, k, v, src in sources))
by_sub = lambda zs: dict(collections.Counter(z.split("/")[0] for z in zs))
with open(os.path.join(OUT, "missing_values.tsv"), "w") as f:
    f.write("key\tn_images\tby_subject\tvalues_seen_elsewhere_in_dataset (not applied)\n")
    for k, zs in sorted(missing.items()):
        f.write(f"{k}\t{len(zs)}\t{json.dumps(by_sub(zs))}\t{json.dumps(dict(seen.get(k, {})))}\n")
with open(os.path.join(OUT, "missing_by_image.tsv"), "w") as f:
    f.write("zarr_path\tmissing_keys\n")
    per = collections.defaultdict(list)
    for k, zs in missing.items():
        for z in zs:
            per[z].append(k)
    for z in sorted(per):
        f.write(f"{z}\t{','.join(sorted(per[z]))}\n")

ren_lines = "".join(f"      - {s}: sample-{o} -> sample-{n}\n" for (s, o), n in sorted(sample_renames.items()))
miss_lines = "".join(f"    - {k}: {len(zs)} images ({', '.join(f'{s} {n}' for s, n in by_sub(zs).items())})\n"
                     for k, zs in sorted(missing.items()))
n_created = sum(1 for s, c, z in out_side.values() if c)
open(os.path.join(DS, "CHANGES"), "w").write(f"""1.0.0 {TODAY}
  - Brought the dataset to BIDS 1.11.2 (microscopy):
    - dataset_description.json: BIDSVersion 1.11.2; License CC-BY-4.0 as in the
      DANDI metadata (the file said MIT); Authors from the paper describing these
      data (Park et al., Science 2024, doi:10.1126/science.adh9979), as a starting point.
    - Added README.md, CHANGES, participants.tsv, .bidsignore, samples.json and
      sessions.json; samples.tsv now lists every sample with sub-/sample- prefixes.
    - Sidecars: ChunkTransformMatrix(Axis) -> ChunkTransformationMatrix(Axis),
      Environment -> SampleEnvironment ("exvivo" -> "ex vivo"); NumericalAperture,
      Magnification ("2x" -> 2) and SliceThickness are numbers.
    - {n_created} images had no sidecar; sidecars were added. Values come only from
      the image's own OME-Zarr metadata (PixelSize, PixelSizeUnits), its filename
      (SampleStaining), or sidecars of the same subject and sample when they all
      agree. Every added value and its source is listed in
      code/bids-update-2026-12/sidecar_sources.tsv.
    - Sample labels contained underscores (the stain repeated after the label), which
      BIDS does not allow; the suffix was dropped (the stain entity keeps it), and
      the old labels are kept in samples.tsv (source_sample_labels):
{ren_lines}    - Removed {len(deletions)} sample photos that sat in a session folder without a
      ses- entity; each is byte-identical to a correctly named photo of the same
      sample (code/bids-update-2026-12/deletions.tsv).
    - _illum_corr images (sub-MITU01h3, sample-12) kept and listed in .bidsignore;
      see README.md.
    - Images converted to Zarr v3 (sharded, shards under 5 GB) with OME-Zarr 0.6
      metadata: chunk bytes copied unchanged and checked against the source; coarser
      levels' translations offset by (f-1)/2 voxels so each level stays aligned with
      level 0 (the pyramids are 2x2x2 block means). Scripts and maps in
      code/bids-update-2026-12/.
  - Values not available anywhere in the dataset (left out, not assumed; per image in
    code/bids-update-2026-12/missing_by_image.tsv):
{miss_lines}""")

code = os.path.join(DS, "code", "bids-update-2026-12")
os.makedirs(code, exist_ok=True)
for f in ("renames.tsv", "deletions.tsv", "sidecar_sources.tsv", "missing_values.tsv", "missing_by_image.tsv"):
    shutil.copy(os.path.join(OUT, f), code)
here = os.path.dirname(os.path.abspath(__file__))
for f in ("bidsfix108.py", "reshard108.py", "inv108.py"):
    shutil.copy(os.path.join(here, f), code)
open(os.path.join(code, "README.md"), "w").write(
    "Provenance of the 2026-12 update (see ../../CHANGES): rename and deletion maps,\n"
    "the source of every added sidecar value, the values not available, and the scripts\n"
    "that made the changes (bidsfix108.py: metadata; reshard108.py: Zarr v2 -> v3 /\n"
    "OME-Zarr 0.6; inv108.py: metadata inventory).\n")

plan = {"assets": len(assets), "renames": len(renames), "deletions": len(deletions), "sample_renames": len(sample_renames),
        "sidecars_written": len(out_side), "sidecars_created": n_created,
        "values_added": len(sources), "missing": {k: len(v) for k, v in missing.items()},
        "illum_corr": illum}
json.dump(plan, open(os.path.join(OUT, "plan.json"), "w"), indent=1)
print(json.dumps(plan, indent=1)[:3000])
