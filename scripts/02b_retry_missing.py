import subprocess, os, time

DATASETS = os.path.abspath("refs/bin/datasets")
accs = [l.strip() for l in open("work/missing_downloads.txt") if l.strip()]
print("retrying:", len(accs))

os.makedirs("genomes", exist_ok=True)
batch = 25
still_missing = []
for i in range(0, len(accs), batch):
    chunk = accs[i:i+batch]
    zpath = f"work/retry_{i}.zip"
    ok = False
    for attempt in range(3):
        cmd = [DATASETS, "download", "genome", "accession", *chunk,
               "--include", "protein,gff3", "--filename", zpath, "--no-progressbar"]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if r.returncode == 0:
            ok = True
            break
        print(f"  attempt {attempt} failed for batch {i}: {r.stderr[-300:]}")
        time.sleep(5)
    if not ok:
        still_missing.extend(chunk)
        continue
    subprocess.run(["unzip","-oq",zpath,"-d",f"work/retry_{i}_out"], check=True)
    src = f"work/retry_{i}_out/ncbi_dataset/data"
    for acc in chunk:
        d = os.path.join(src, acc)
        if not os.path.isdir(d):
            still_missing.append(acc); continue
        dst = os.path.join("genomes", acc)
        os.makedirs(dst, exist_ok=True)
        for fn in os.listdir(d):
            os.replace(os.path.join(d, fn), os.path.join(dst, fn))
    os.remove(zpath)
    subprocess.run(["rm","-rf",f"work/retry_{i}_out"])
    print(f"  batch {i}-{i+batch} done", flush=True)
    time.sleep(0.3)

with open("work/still_missing.txt","w") as f:
    f.write("\n".join(still_missing))
print("DONE. still missing after retry:", len(still_missing))
