#!/usr/bin/env python3
"""Collect one FASTA per strain of the final S matrix from several folders.

Originals are only read. For every id in Data/proteome_ids.tsv the script takes
the file whose protein ids match the annotation stored in this repository, so
the choice depends on the content of the files and not on their folder or date.
Strains annotated in both releases (2022 and 2024) are assigned by comparing
their KOs with the KO-by-strain matrix (--ko-matrix, needs Rscript). When a
strain has two columns in the matrix the last one is used, as in
Scripts/6_Derive_Smatrix/derive5Sept2025smat.R (older columns are deleted there).
Files with another name are found through their protein ids.

Usage:
  python3 collect_proteomes.py --out OUT [--ko-matrix kosbyspe_25816_331.rda]
          [--choose 1123263=2022,411465=2024] FOLDER [FOLDER ...]

Writes OUT/output.<id>.fasta, OUT/release.tsv and OUT/collection_report.tsv
"""
import argparse, collections, csv, gzip, os, re, shutil, subprocess, sys, tarfile, tempfile

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
ARCHIVES = {"2022": "DCVLTN_reverseB_microbeAnnotatorOutput_relDec202022.tar.gz",
            "2024": "all_16fusobact_7segata2019.tar.gz"}
KO = re.compile(r"K\d{5}$")
# single-copy genes expected in practically every complete bacterial genome
CORE = {"rpoB": "K03043", "rpoC": "K03046", "rpsB": "K02967", "rplB": "K02886",
        "rpsC": "K02982", "alaS": "K01872", "leuS": "K01869", "pgk": "K00927"}

def read_annotations(ids):
    """{id: {release: (protein ids, KOs)}} for non-empty annotations"""
    ann = collections.defaultdict(dict)
    for rel, name in ARCHIVES.items():
        path = os.path.join(ROOT, "Data", name)
        if not os.path.exists(path):
            sys.exit(f"ERROR: {path} not found")
        with tarfile.open(path) as tar:
            for m in tar:
                hit = re.search(r"(?:^|/)output\.([^/]+)\.fasta\.annot$", m.name)
                if not (hit and hit.group(1) in ids and m.isfile()):
                    continue
                prot, kos = set(), set()
                for line in tar.extractfile(m).read().decode("utf-8", "replace").split("\n")[1:]:
                    c = line.split("\t")
                    if c[0]:
                        prot.add(c[0])
                    if len(c) > 3 and KO.match(c[3]):
                        kos.add(c[3])
                if prot:
                    ann[hit.group(1)][rel] = (prot, kos)
    return ann

R_CODE = r'''
a <- commandArgs(TRUE); e <- new.env(); load(a[1], envir = e); ids <- strsplit(a[3], ",")[[1]]
for (n in ls(e)) { m <- e[[n]]
  if (length(dim(m)) != 2) next
  if (!any(grepl("^K[0-9]{5}$", rownames(m)))) m <- t(m)
  if (!any(grepl("^K[0-9]{5}$", rownames(m)))) next
  cn <- sub("^X", "", colnames(m)); con <- file(a[2], "w")
  for (i in ids) { j <- which(cn == i); if (length(j) == 0) next; nc <- length(j); j <- max(j)
    v <- as.numeric(as.matrix(m[, j])); k <- rownames(m)[!is.na(v) & v != 0]
    writeLines(paste(i, nc, k, sep = "\t"), con) }
  close(con); quit(status = 0) }
stop("no KO-by-strain matrix in this file")
'''

def read_ko_matrix(path, ids):
    with open(path, "rb") as f:
        if f.read(20).startswith(b"version https://git"):
            sys.exit(f"ERROR: {path} is only a Git LFS pointer. Run 'git lfs pull' in that repository.")
    if not shutil.which("Rscript"):
        sys.exit("ERROR: Rscript not found. Try 'conda deactivate', or use --choose.")
    with tempfile.TemporaryDirectory() as d:
        code, out = os.path.join(d, "x.R"), os.path.join(d, "x.tsv")
        with open(code, "w") as f:
            f.write(R_CODE)
        subprocess.run(["Rscript", code, path, out, ",".join(ids)], check=True)
        res, ncol = collections.defaultdict(set), {}
        with open(out) as f:
            for line in f:
                i, n, k = line.rstrip("\n").split("\t")
                res[i].add(k)
                ncol[i] = int(n)
    return res, ncol

def jaccard(a, b):
    return len(a & b) / len(a | b) if a | b else 0.0

def opener(path, mode="rt"):
    kw = {} if "b" in mode else {"errors": "replace"}
    return gzip.open(path, mode, **kw) if path.endswith(".gz") else open(path, mode, **kw)

def fasta_ids(path, limit=None):
    s = set()
    try:
        with opener(path) as f:
            for line in f:
                if line.startswith(">"):
                    s.add((line[1:].split() or [""])[0])
                    if limit and len(s) >= limit:
                        break
                elif limit and not s and line.strip():
                    break
    except (OSError, EOFError) as e:
        print(f"  cannot read {path}: {e}")
    return s

def check_annotation(used, ann, release, taxa):
    sim = sorted((jaccard(used[i], ann[i][release[i]][1]), i) for i in taxa if i in used and i in release)
    if not sim:
        return
    print(f"\nIs this annotation the source of the matrix? {len(sim)} strains compared:")
    print(f"  median KO similarity {sim[len(sim) // 2][0]:.3f}; {sum(x >= 0.9 for x, _ in sim)} strains at 0.9 or more")
    print("Share of these strains with housekeeping genes (expected: close to 100%)")
    print("  gene   KO       matrix  annotation")
    for g, k in CORE.items():
        print(f"  {g:<6} {k}  {sum(k in used[i] for _, i in sim) / len(sim):>5.0%}  "
              f"{sum(k in ann[i][release[i]][1] for _, i in sim) / len(sim):>9.0%}")

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("folders", nargs="+")
    p.add_argument("--out", required=True)
    p.add_argument("--ko-matrix")
    p.add_argument("--choose", default="")
    a = p.parse_args()

    with open(os.path.join(ROOT, "Data", "proteome_ids.tsv")) as f:
        taxa = {r["id"]: r["taxon"] for r in csv.DictReader(f, delimiter="\t")}
    for d in a.folders:
        if not os.path.isdir(d):
            sys.exit(f"ERROR: folder not found (is the disk mounted?): {d}")
    out = os.path.abspath(a.out)
    if os.path.isdir(out) and os.listdir(out):
        sys.exit(f"ERROR: {out} is not empty. Choose a new folder.")

    print("Reading the annotations in Data/ ...")
    ann = read_annotations(set(taxa))
    release = {i: next(iter(r)) for i, r in ann.items() if len(r) == 1}
    both = [i for i in taxa if len(ann[i]) == 2]
    for item in filter(None, a.choose.split(",")):
        i, _, r = item.partition("=")
        if r not in ann.get(i, {}):
            sys.exit(f"ERROR: --choose {item}: no such strain or release")
        release[i] = r
    todo = [i for i in both if i not in release]
    if a.ko_matrix:
        used, ncol = read_ko_matrix(a.ko_matrix, list(taxa))
        print("\nStrains in both releases: similarity of their KOs to the matrix (1 = identical)")
        for i in todo:
            if i not in used:
                print(f"  {i:<9} not in the matrix                        {taxa[i]}"); continue
            k22, k24 = ann[i]["2022"][1], ann[i]["2024"][1]
            s = {"2022": jaccard(used[i], k22), "2024": jaccard(used[i], k24)}
            u = jaccard(used[i], k22 | k24)
            best = max(s, key=s.get)
            clear = s[best] >= 0.90 and s[best] > u and abs(s["2022"] - s["2024"]) >= 0.01
            if clear:
                release[i] = best
            print(f"  {i:<9} 2022={s['2022']:.3f} 2024={s['2024']:.3f} merged={u:.3f} -> {best if clear else 'UNCLEAR'}  {taxa[i]}"
                  + (f" (last of {ncol[i]} columns)" if ncol[i] > 1 else ""))
        check_annotation(used, ann, release, taxa)

    print("\nLooking for the FASTA files ...")
    found, others = collections.defaultdict(list), []
    for d in a.folders:
        for dp, _, fs in os.walk(d):
            for f in fs:
                hit = re.match(r"output\.(.+)\.fasta$", f)
                if hit and hit.group(1) in taxa:
                    found[hit.group(1)].append(os.path.join(dp, f))
                elif re.search(r"\.(fasta|fa|faa|fas)(\.gz)?$", f):
                    others.append(os.path.join(dp, f))

    def best_match(i):
        want = ann[i][release[i]][0]
        score = {f: fasta_ids(f) for f in found[i]}
        src = max(score, key=lambda f: jaccard(want, score[f]))
        return src, len(want & score[src]) / len(want), len(score[src] - want)

    match = {i: best_match(i) for i in taxa if i in release and found[i]}
    left = [i for i in taxa if i in release and (i not in match or match[i][1] < 0.99)]
    if left and others:
        print(f"Checking {len(others)} other FASTA files for {len(left)} strains ...")
        for f in others:
            head = fasta_ids(f, 5)
            for i in left:
                if head & ann[i][release[i]][0]:
                    found[i].append(f)
        match.update({i: best_match(i) for i in left if found[i]})

    os.makedirs(out, exist_ok=True)
    rows, count = [], collections.Counter()
    for i, t in taxa.items():
        rel, src, cov, extra = release.get(i, ""), "", "", ""
        if not rel:
            status = "RELEASE_UNCLEAR"
        elif not found[i]:
            status = "NO_FASTA"
        else:
            src, cov, extra = match[i]
            status = "OK" if cov >= 0.99 else "MISMATCH"
            if status == "OK":
                with opener(src, "rb") as fi, open(os.path.join(out, f"output.{i}.fasta"), "wb") as fo:
                    shutil.copyfileobj(fi, fo)
        count[status] += 1
        rows.append([i, t, rel, status, f"{cov:.4f}" if cov != "" else "", extra, src])

    with open(os.path.join(out, "collection_report.tsv"), "w") as f:
        f.write("id\ttaxon\trelease\tstatus\tannotated_proteins_found\tproteins_not_in_annotation\tsource\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    with open(os.path.join(out, "release.tsv"), "w") as f:
        f.writelines(f"{r[0]}\t{r[2]}\n" for r in rows if r[3] == "OK")
    for r in rows:
        if r[3] != "OK":
            print(f"  {r[3]:<16} {r[0]:<12} {r[1]}" + (f"  ({float(r[4]):.0%} of the annotated proteins)" if r[4] else ""))
    c = collections.Counter(r[2] for r in rows if r[3] == "OK")
    print(f"\nCopied {count['OK']} of {len(taxa)} proteomes to {out}"
          f" (2022: {c['2022']}, 2024: {c['2024']})\nDetails: {os.path.join(out, 'collection_report.tsv')}")
    sys.exit(0 if count["OK"] == len(taxa) else 1)

if __name__ == "__main__":
    main()
