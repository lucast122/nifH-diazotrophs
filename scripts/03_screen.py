import os, subprocess, glob, json, sys
import pandas as pd

GENOMES_DIR = "genomes"
WORK = "work"
os.makedirs(WORK, exist_ok=True)
NIF_HMM = os.path.abspath("refs/nif_panel.hmm")
ZEHR_DMND = os.path.abspath("refs/nifH_zehr_prot.dmnd")
SWISSPROT_DMND = os.path.abspath("refs/feproteins_ref.dmnd")
DIAMOND = "/mnt/disk2/tools/diamond"

FE_PROTEIN_MODELS = {"TIGR01287","TIGR01281","TIGR02016"}   # nifH, bchL, bchX
STRUCTURAL_MODELS = {"TIGR01282":"nifD","TIGR01286":"nifK","TIGR01283":"nifE",
                      "TIGR01285":"nifN","TIGR01290":"nifB",
                      "TIGR01860":"vnfD","TIGR01861":"anfD","TIGR01284":"altNitrogAlpha"}

def find_faa(acc_dir):
    for f in glob.glob(os.path.join(acc_dir, "*protein.faa")) + glob.glob(os.path.join(acc_dir,"protein.faa")):
        return f
    return None

def find_gff(acc_dir):
    for f in glob.glob(os.path.join(acc_dir, "*genomic.gff")) + glob.glob(os.path.join(acc_dir,"genomic.gff")):
        return f
    return None

def run_hmmsearch(faa, out_tbl):
    cmd = ["hmmsearch","--cut_tc","--tblout", out_tbl, NIF_HMM, faa]
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

def parse_hmmtbl(path):
    hits = []
    if not os.path.exists(path): return hits
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            parts = line.split()
            target, acc_model, evalue, score = parts[0], parts[3], float(parts[4]), float(parts[5])
            hits.append((target, acc_model, evalue, score))
    return hits

def gff_gene_positions(gff_path):
    # map protein_id (from CDS Dbxref/protein_id attr) -> (contig, start, index-order)
    positions = {}
    if not gff_path or not os.path.exists(gff_path): return positions
    order_counter = {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip(): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS": continue
            contig, start = cols[0], int(cols[3])
            attrs = cols[8]
            pid = None
            for kv in attrs.split(";"):
                if kv.startswith("protein_id="):
                    pid = kv.split("=",1)[1]; break
            if pid is None: continue
            idx = order_counter.get(contig, 0)
            positions[pid] = (contig, start, idx)
            order_counter[contig] = idx + 1
    return positions

def diamond_best_hit(query_faa_subset, db, out_tsv):
    cmd = [DIAMOND, "blastp", "-q", query_faa_subset, "-d", db,
           "-o", out_tsv, "--max-target-seqs", "1", "--outfmt", "6",
           "qseqid","sseqid","pident","length","evalue","bitscore",
           "--quiet"]
    subprocess.run(cmd, check=True)
    best = {}
    if os.path.exists(out_tsv):
        with open(out_tsv) as f:
            for line in f:
                p = line.strip().split("\t")
                if p[0] not in best:
                    best[p[0]] = p[1]  # sseqid, first = best (diamond default sort)
    return best

def classify(hmm_model, zehr_label, swissprot_label, context_flag):
    # context_flag in {"nifDK","vnfD_anfD","bchNB", None}
    if hmm_model == "TIGR01287":  # nifH-family hit
        if context_flag == "nifDK":
            return "nifH"
        if context_flag == "vnfD_anfD":
            return "vnfH_or_anfH"
        # fall back to zehr cluster / swissprot
        if zehr_label in ("ClusterI","ClusterIII"):
            return "nifH"
        if zehr_label == "ClusterII":
            return "vnfH_or_anfH"
        if zehr_label in ("ClusterIV","ClusterV"):
            return "paralog_excluded"
        if swissprot_label in ("vnfH","anfH"):
            return "vnfH_or_anfH"
        if swissprot_label == "nifH":
            return "nifH"
        if swissprot_label in ("bchL","chlL","bchX","nflH"):
            return "paralog_excluded"
        return "ambiguous_feprotein"
    elif hmm_model in ("TIGR01281","TIGR02016"):
        return "paralog_excluded"
    return "other"

def process_genome(acc, acc_dir):
    faa = find_faa(acc_dir)
    gff = find_gff(acc_dir)
    if not faa:
        return {"Assembly": acc, "status": "no_faa"}
    tbl = os.path.join(WORK, "hmm", f"{acc}.tbl")
    os.makedirs(os.path.dirname(tbl), exist_ok=True)
    try:
        run_hmmsearch(faa, tbl)
    except Exception as e:
        return {"Assembly": acc, "status": f"hmm_fail:{e}"}
    hits = parse_hmmtbl(tbl)
    if not hits:
        return {"Assembly": acc, "status": "no_hits", "n_fe_protein":0}

    by_target = {}
    for target, model, ev, score in hits:
        if target not in by_target or score > by_target[target][1]:
            by_target[target] = (model, score)

    fe_targets = [t for t,(m,s) in by_target.items() if m in FE_PROTEIN_MODELS]
    # Structural-gene presence uses ALL raw hits passing --cut_tc, not the per-target best model,
    # because bifunctional fusion proteins (e.g. NifEN in many cyanobacteria) legitimately score
    # above cutoff for two different structural models on the same protein.
    struct_hits = {model_name: [] for model_name in STRUCTURAL_MODELS.values()}
    for target, model, ev, score in hits:
        if model in STRUCTURAL_MODELS:
            struct_hits[STRUCTURAL_MODELS[model]].append(target)

    positions = gff_gene_positions(gff)

    zehr_labels, sp_labels = {}, {}
    if fe_targets:
        subset_faa = os.path.join(WORK, "hmm", f"{acc}.fe.faa")
        want = set(fe_targets)
        with open(faa) as fin, open(subset_faa,"w") as fout:
            write = False
            for line in fin:
                if line.startswith(">"):
                    header_id = line[1:].split()[0]
                    write = header_id in want
                if write: fout.write(line)
        zehr_out = os.path.join(WORK,"hmm", f"{acc}.zehr.tsv")
        sp_out = os.path.join(WORK,"hmm", f"{acc}.sp.tsv")
        best_z = diamond_best_hit(subset_faa, ZEHR_DMND, zehr_out)
        best_s = diamond_best_hit(subset_faa, SWISSPROT_DMND, sp_out)
        for q, s in best_z.items():
            zehr_labels[q] = s.split("__")[0]
        for q, s in best_s.items():
            sp_labels[q] = s.split("__")[0]

    def context_for(target):
        if target not in positions: return None
        contig, start, idx = positions[target]
        window = set()
        for prot_id,(c,s,i) in positions.items():
            if c == contig and abs(i - idx) <= 6:
                window.add(prot_id)
        has_nifDK = any(p in window for p in struct_hits["nifD"]) and any(p in window for p in struct_hits["nifK"])
        has_altDK = (any(p in window for p in struct_hits["vnfD"]) or any(p in window for p in struct_hits["anfD"]))
        if has_nifDK and not has_altDK: return "nifDK"
        if has_altDK: return "vnfD_anfD"
        return None

    counts = {"nifH":0,"vnfH_or_anfH":0,"paralog_excluded":0,"ambiguous_feprotein":0,"other":0}
    per_hit_rows = []
    for t in fe_targets:
        model = by_target[t][0]
        ctx = context_for(t)
        cls = classify(model, zehr_labels.get(t), sp_labels.get(t), ctx)
        counts[cls] = counts.get(cls,0) + 1
        per_hit_rows.append({"Assembly":acc,"protein_id":t,"hmm_model":model,
                              "zehr_cluster":zehr_labels.get(t),"swissprot_label":sp_labels.get(t),
                              "context":ctx,"classification":cls})

    has_nifD = len(struct_hits["nifD"]) > 0
    has_nifK = len(struct_hits["nifK"]) > 0
    has_nifE = len(struct_hits["nifE"]) > 0
    has_nifN = len(struct_hits["nifN"]) > 0
    has_nifB = len(struct_hits["nifB"]) > 0

    result = {"Assembly":acc, "status":"ok",
              "n_fe_protein_total": len(fe_targets),
              "nifH_copies": counts["nifH"],
              "alt_nitrogenase_copies": counts["vnfH_or_anfH"],
              "paralog_excluded_copies": counts["paralog_excluded"],
              "ambiguous_copies": counts["ambiguous_feprotein"],
              "has_nifD": has_nifD, "has_nifK": has_nifK,
              "has_nifE": has_nifE, "has_nifN": has_nifN, "has_nifB": has_nifB}
    return result, per_hit_rows

def _worker(args):
    acc, acc_dir = args
    if not os.path.isdir(acc_dir):
        return {"Assembly": acc, "status": "missing_download"}, []
    out = process_genome(acc, acc_dir)
    if isinstance(out, tuple):
        return out
    return out, []

def main():
    import concurrent.futures as cf
    df = pd.read_csv("work/candidate_assemblies.tsv", sep="\t", dtype=str)
    n = len(df)
    jobs = [(row["Assembly"], os.path.join(GENOMES_DIR, row["Assembly"])) for _, row in df.iterrows()]

    results = []
    all_hits = []
    nworkers = int(os.environ.get("NIFH_WORKERS", "32"))
    done = 0
    with cf.ProcessPoolExecutor(max_workers=nworkers) as ex:
        for res, hitrows in ex.map(_worker, jobs, chunksize=4):
            results.append(res)
            all_hits.extend(hitrows)
            done += 1
            if done % 200 == 0:
                print(f"  processed {done}/{n}", flush=True)

    pd.DataFrame(results).to_csv("work/per_genome_hits.tsv", sep="\t", index=False)
    pd.DataFrame(all_hits).to_csv("work/per_hit_detail.tsv", sep="\t", index=False)
    print("DONE. genomes processed:", len(results))

if __name__ == "__main__":
    main()
