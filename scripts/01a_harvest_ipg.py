import urllib.request, urllib.parse, time, json, os, sys

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
os.makedirs("work", exist_ok=True)

def fetch(url, data=None, retries=5, timeout=60):
    for i in range(retries):
        try:
            req = urllib.request.Request(url, data=data)
            return urllib.request.urlopen(req, timeout=timeout).read().decode()
        except Exception as e:
            print("  retry", i, e, file=sys.stderr)
            time.sleep(3 + i*3)
    raise RuntimeError("failed: "+url)

# 1) Broad discovery query: any RefSeq protein annotated as nifH-family in Bacteria or Archaea
QUERY = ('(nifH[gene name] OR "nitrogenase iron protein"[Protein Name] '
         'OR "nitrogenase reductase"[Protein Name]) AND refseq[filter] '
         'AND (txid2[orgn] OR txid2157[orgn])')

esearch_url = BASE + "/esearch.fcgi"
params = urllib.parse.urlencode({
    "db":"protein","term":QUERY,"usehistory":"y","retmax":0
}).encode()
r = fetch(esearch_url, data=params)
webenv = r.split("<WebEnv>")[1].split("</WebEnv>")[0]
qkey = r.split("<QueryKey>")[1].split("</QueryKey>")[0]
count = int(r.split("<Count>")[1].split("</Count>")[0])
print("total candidate proteins:", count)

# 2) Fetch protein UIDs in batches (need UID list to batch efetch ipg reliably)
uids = []
step = 5000
for start in range(0, count, step):
    params = urllib.parse.urlencode({
        "db":"protein","query_key":qkey,"WebEnv":webenv,
        "retstart":start,"retmax":step
    }).encode()
    txt = fetch(esearch_url, data=params)
    batch = [x.split("</Id>")[0] for x in txt.split("<Id>")[1:]]
    uids.extend(batch)
    print(f"  fetched uid batch {start}-{start+step}: {len(batch)} (total {len(uids)})")
    time.sleep(0.4)

with open("work/nifh_protein_uids.txt","w") as f:
    f.write("\n".join(uids))
print("TOTAL UIDS:", len(uids))
