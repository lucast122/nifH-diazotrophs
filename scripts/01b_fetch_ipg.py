import urllib.request, urllib.parse, time, sys, os

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def fetch(url, data=None, retries=6, timeout=90):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, data=data)
            return urllib.request.urlopen(req, timeout=timeout).read().decode()
        except Exception as e:
            print("  retry", i, e, file=sys.stderr)
            time.sleep(4 + i*4)
    raise RuntimeError("failed: "+url)

uids = [l.strip() for l in open("work/nifh_protein_uids.txt") if l.strip()]
print("total uids:", len(uids))

efetch_url = BASE + "/efetch.fcgi"
outpath = "work/ipg_raw.tsv"
batch_size = 200
done = 0
with open(outpath, "w") as out:
    header_written = False
    for start in range(0, len(uids), batch_size):
        batch = uids[start:start+batch_size]
        params = urllib.parse.urlencode({
            "db":"protein","id":",".join(batch),
            "rettype":"ipg","retmode":"text"
        }).encode()
        txt = fetch(efetch_url, data=params)
        lines = txt.splitlines()
        if not lines:
            print("EMPTY batch at", start); continue
        if not header_written:
            out.write(lines[0] + "\n")
            header_written = True
        for l in lines[1:]:
            if l.strip() and not l.startswith("Id\t"):
                out.write(l + "\n")
        done += len(batch)
        if (start // batch_size) % 5 == 0:
            print(f"  progress {done}/{len(uids)}")
        time.sleep(0.4)
print("DONE. wrote", outpath)
