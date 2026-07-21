import pandas as pd, subprocess, os, sys, time

df = pd.read_csv("work/candidate_assemblies.tsv", sep="\t", dtype=str)
print("candidate genomes to download:", len(df))

os.makedirs("genomes", exist_ok=True)
DATASETS = os.path.abspath("refs/bin/datasets")

accs = df["Assembly"].tolist()
batch = 100
missing = []
for i in range(0, len(accs), batch):
    chunk = accs[i:i+batch]
    zpath = f"work/dl_batch_{i}.zip"
    cmd = [DATASETS, "download", "genome", "accession", *chunk,
           "--include", "protein,gff3",
           "--filename", zpath, "--no-progressbar"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        print("BATCH FAIL", i, r.stderr[-2000:])
        missing.extend(chunk)
        continue
    subprocess.run(["unzip","-oq",zpath,"-d",f"work/dl_batch_{i}"], check=True)
    src = f"work/dl_batch_{i}/ncbi_dataset/data"
    for acc in chunk:
        d = os.path.join(src, acc)
        if not os.path.isdir(d):
            missing.append(acc); continue
        dst = os.path.join("genomes", acc)
        os.makedirs(dst, exist_ok=True)
        for fn in os.listdir(d):
            os.replace(os.path.join(d, fn), os.path.join(dst, fn))
    os.remove(zpath)
    subprocess.run(["rm","-rf",f"work/dl_batch_{i}"])
    print(f"  batch {i}-{i+batch} done ({len(chunk)} accessions)")
    time.sleep(0.2)

with open("work/missing_downloads.txt","w") as f:
    f.write("\n".join(missing))
print("DONE. missing:", len(missing))
