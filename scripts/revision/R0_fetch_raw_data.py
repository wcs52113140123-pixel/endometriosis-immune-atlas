"""
R0_fetch_raw_data.py -- fetch the raw single-cell inputs the revision needs that are not
already in data/raw/ (immune-composition track).

Run from the repository root:  python scripts/revision/R0_fetch_raw_data.py [--only rds|gse247695|gse213216]

Everything is written OUTSIDE the repository (project disk is nearly full), under
    $EAOC_SCRATCH  (default $EAOC_SCRATCH_ROOT/immune)
  raw/GSE247695/<GSM>/{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz}   8 GEO samples
  raw/GSE213216/<GSM>.h5          GEO samples listed in data/interim/donor_metadata_revision.csv
                                  with in_atlas_rebuild == True but absent from data/raw/GSE213216
  GSE266265/GSE266265_EndoAtlas.rds   whole-atlas Seurat object (41.7 GB); GEO has no per-sample matrices for
                                      GSE266265 (the only other file, GSE266265_epithelial_cells_monocle3.rds, is an
                                      epithelial subset and is not used)

The RDS is downloaded with parallel HTTP range requests into a pre-allocated file; progress per
part is recorded in a JSON sidecar so an interrupted run resumes where it stopped. Completion is
verified against the server Content-Length and with a full gzip CRC check (gzip -t).

GSE213216 samples with no processed file in GEO (Sample_supplementary_file_1 = NONE) cannot be
fetched from GEO and are reported, not reconstructed.
"""
import os, sys, json, glob, gzip, shutil, tarfile, subprocess, argparse, time, threading
from concurrent.futures import ThreadPoolExecutor

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
_SCRATCH_ROOT = os.environ.get("EAOC_SCRATCH_ROOT", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "scratch"))  # large intermediates; see scripts/revision/README.md
SCR = os.environ.get("EAOC_SCRATCH", os.path.join(_SCRATCH_ROOT, "immune"))
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
RDS_URL = f"{GEO}/series/GSE266nnn/GSE266265/suppl/GSE266265_EndoAtlas.rds"


def curl_to_file(url, dest, retries=8):
    tmp = dest + ".part"
    if os.path.exists(dest) and os.path.getsize(dest) == content_length(url):
        return dest            # completed by an earlier (interrupted) run
    for k in range(retries):
        r = subprocess.run(["curl", "-s", "-f", "-L", "--retry", "5", "-C", "-", "-o", tmp, url])
        if r.returncode == 0 and os.path.getsize(tmp) > 0:
            os.replace(tmp, dest); return dest
        time.sleep(5 * (k + 1))
    raise RuntimeError(f"failed: {url}")


def content_length(url):
    out = subprocess.run(["curl", "-sI", "-L", url], capture_output=True, text=True).stdout
    n = [int(l.split(":")[1]) for l in out.splitlines() if l.lower().startswith("content-length")]
    return n[-1]


# ----------------------------------------------------------------------------- GSE266265 RDS
def fetch_rds(n_parts=12, chunk=1 << 22):
    out_dir = os.path.join(SCR, "GSE266265"); os.makedirs(out_dir, exist_ok=True)
    dest = os.path.join(out_dir, "GSE266265_EndoAtlas.rds")
    status_f = dest + ".parts.json"
    total = content_length(RDS_URL)
    print("GSE266265 RDS content-length:", total, flush=True)
    if os.path.exists(dest) and not os.path.exists(status_f) and os.path.getsize(dest) == total:
        print("already complete"); return dest
    if os.path.exists(status_f):
        st = json.load(open(status_f))
        assert st["total"] == total, "server size changed"
    else:
        step = total // n_parts
        parts = [[i * step, (total - 1) if i == n_parts - 1 else (i + 1) * step - 1, 0] for i in range(n_parts)]
        st = {"total": total, "parts": parts}
        with open(dest, "wb") as f: f.truncate(total)
        json.dump(st, open(status_f, "w"))
    lock = threading.Lock()

    def save():
        with lock:
            json.dump(st, open(status_f + ".tmp", "w")); os.replace(status_f + ".tmp", status_f)

    def worker(i):
        a, b, done = st["parts"][i]
        attempts = 0
        while a + done <= b:
            start = a + done
            p = subprocess.Popen(["curl", "-s", "-f", "-r", f"{start}-{b}", RDS_URL], stdout=subprocess.PIPE)
            with open(dest, "r+b") as f:
                f.seek(start)
                since = 0
                while True:
                    buf = p.stdout.read(chunk)
                    if not buf: break
                    f.write(buf); done += len(buf); since += len(buf)
                    if since >= 64 * chunk:
                        f.flush(); st["parts"][i][2] = done; save(); since = 0
                f.flush()
            p.wait(); st["parts"][i][2] = done; save()
            if a + done <= b:
                attempts += 1
                if attempts > 50: raise RuntimeError(f"part {i} stalled")
                time.sleep(min(60, 5 * attempts))
        return i

    def reporter():
        while not all(a + d > b for a, b, d in st["parts"]):
            got = sum(d for _, _, d in st["parts"])
            print(f"  {time.strftime('%H:%M:%S')} {got/1e9:.2f}/{total/1e9:.2f} GB", flush=True)
            time.sleep(120)

    threading.Thread(target=reporter, daemon=True).start()
    with ThreadPoolExecutor(n_parts) as ex:
        list(ex.map(worker, range(n_parts)))
    assert all(a + d == b + 1 for a, b, d in st["parts"]), st["parts"]
    assert os.path.getsize(dest) == total
    print("verifying gzip CRC (gzip -t) ...", flush=True)
    r = subprocess.run(["gzip", "-t", dest])
    if r.returncode != 0:
        raise RuntimeError("gzip integrity check failed; delete the status file to restart")
    os.remove(status_f)
    print("GSE266265 RDS complete and verified:", dest, os.path.getsize(dest), flush=True)
    return dest


# ----------------------------------------------------------------------------- GSE247695
GSE247695 = {"GSM7898985": "E_002_1", "GSM7898986": "E_398_1", "GSM7898987": "E_421_1",
             "GSM7898988": "E_432_1", "GSM7898989": "P_002_4", "GSM7898990": "P_432_5",
             "GSM7898991": "P_398_4", "GSM7898992": "P_421_4"}


def fetch_gse247695():
    base = os.path.join(SCR, "raw", "GSE247695")
    for gsm, tag in GSE247695.items():
        d = os.path.join(base, gsm); os.makedirs(d, exist_ok=True)
        for kind, fn in [("barcodes.tsv.gz", "barcodes.tsv.gz"), ("features.tsv.gz", "features.tsv.gz"),
                         ("matrix.mtx.gz", "matrix.mtx.gz")]:
            dest = os.path.join(d, fn)
            if os.path.exists(dest): continue
            url = f"{GEO}/samples/GSM7898nnn/{gsm}/suppl/{gsm}_{tag}_{kind}"
            curl_to_file(url, dest)
        with gzip.open(os.path.join(d, "matrix.mtx.gz"), "rt") as f:  # integrity: header + dims
            hdr = f.readline(); dims = f.readline()
            while dims.startswith("%"): dims = f.readline()
        print(gsm, tag, "mtx dims", dims.strip(), flush=True)


# ----------------------------------------------------------------------------- GSE213216 gaps
def fetch_gse213216():
    import pandas as pd
    meta = pd.read_csv(os.path.join(REPO, "data/interim/donor_metadata_revision.csv"))
    need = meta[(meta.dataset == "GSE213216") & meta.in_atlas_rebuild].gsm.tolist()
    have = {os.path.basename(p)[:-3] for p in glob.glob(os.path.join(REPO, "data/raw/GSE213216/GSM*.h5"))}
    missing = sorted(set(need) - have)
    base = os.path.join(SCR, "raw", "GSE213216"); os.makedirs(base, exist_ok=True)
    report = []
    for gsm in missing:
        dest = os.path.join(base, f"{gsm}.h5")
        txt = subprocess.run(["curl", "-s", f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}&targ=self&form=text&view=brief"],
                             capture_output=True, text=True).stdout
        sup = [l.split("=", 1)[1].strip() for l in txt.splitlines() if l.startswith("!Sample_supplementary_file")]
        sra = [l.split("=", 1)[1].strip() for l in txt.splitlines() if l.startswith("!Sample_relation") and "SRA" in l]
        if os.path.exists(dest) or glob.glob(os.path.join(base, gsm, "matrix.mtx*")):
            report.append((gsm, "present", dest if os.path.exists(dest) else os.path.join(base, gsm))); continue
        files = [s for s in sup if s.upper() != "NONE"]
        if not files:
            report.append((gsm, "NOT IN GEO (supplementary_file = NONE; raw reads only: " + ";".join(sra) + ")", ""))
            continue
        urls = [f.replace("ftp://", "https://") for f in files]
        tgz = [u for u in urls if u.endswith(".tar.gz")]
        if tgz:   # nested cellranger tarball -> outs/filtered_feature_bc_matrix.h5 (as scripts/00_download_data.py)
            local = curl_to_file(tgz[0], os.path.join(base, os.path.basename(tgz[0])))
            with tarfile.open(local) as tt:
                mem = tt.getmembers()
                h5m = [m for m in mem if m.name.endswith("outs/filtered_feature_bc_matrix.h5")]
                mtx = [m for m in mem if "outs/filtered_feature_bc_matrix/" in m.name and m.isfile()]
                if h5m:
                    tt.extract(h5m[0], base)
                    shutil.move(os.path.join(base, h5m[0].name), dest)
                    top = h5m[0].name.split("/")[0]; how = "fetched (tarball -> filtered h5)"
                elif mtx:   # some GEO tarballs carry only the filtered mtx folder (no .h5)
                    d = os.path.join(base, gsm); os.makedirs(d, exist_ok=True)
                    for m in mtx:
                        tt.extract(m, base)
                        shutil.move(os.path.join(base, m.name), os.path.join(d, os.path.basename(m.name)))
                    top = mtx[0].name.split("/")[0]; dest = d; how = "fetched (tarball -> filtered mtx folder)"
                else:
                    raise RuntimeError(f"{gsm}: no filtered matrix in tarball")
            shutil.rmtree(os.path.join(base, top), ignore_errors=True)
            os.remove(local)
            report.append((gsm, how, dest))
        else:     # flat 10x mtx triplet -> per-GSM folder
            d = os.path.join(base, gsm); os.makedirs(d, exist_ok=True)
            for u in urls:
                for kind in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"):
                    if u.endswith(kind): curl_to_file(u, os.path.join(d, kind))
            report.append((gsm, "fetched (10x mtx folder)", d))
    for r in report: print("\t".join(r), flush=True)
    with open(os.path.join(base, "fetch_report.tsv"), "w") as f:
        f.write("gsm\tstatus\tpath\n"); [f.write("\t".join(r) + "\n") for r in report]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--only", default="all")
    a = ap.parse_args()
    if a.only in ("all", "gse247695"): fetch_gse247695()
    if a.only in ("all", "gse213216"): fetch_gse213216()
    if a.only in ("all", "rds"): fetch_rds()
