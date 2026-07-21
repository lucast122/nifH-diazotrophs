import urllib.parse, urllib.request, time, sys, os
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
Q = {
 "nifH": '(gene:nifH) AND reviewed:true',
 "vnfH": '(gene:vnfH) AND reviewed:true',
 "anfH": '(gene:anfH) AND reviewed:true',
 "bchL": '(gene:bchL) AND reviewed:true',
 "chlL": '(gene:chlL) AND reviewed:true',
 "bchX": '(gene:bchX) AND reviewed:true',
 "nflH": '(gene:nflH) AND reviewed:true',
}
out = open("refs/feproteins_ref.faa","w")
counts={}
for cls,q in Q.items():
    url="https://rest.uniprot.org/uniprotkb/stream?query="+urllib.parse.quote(q)+"&format=fasta"
    for attempt in range(3):
        try:
            data=urllib.request.urlopen(url,timeout=90).read().decode()
            break
        except Exception as e:
            print(cls,"retry",e); time.sleep(5); data=""
    n=0
    for line in data.splitlines():
        if line.startswith(">"):
            # tag header with class + keep accession
            out.write(">"+cls+"__"+line[1:]+"\n"); n+=1
        else:
            out.write(line+"\n")
    counts[cls]=n
    print(f"{cls}: {n}")
    time.sleep(1)
out.close()
print("TOTAL", sum(counts.values()))
