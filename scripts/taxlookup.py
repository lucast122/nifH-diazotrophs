import os

def load_taxdump(taxdump_dir):
    parent = {}
    rank = {}
    with open(os.path.join(taxdump_dir, "nodes.dmp")) as f:
        for line in f:
            p = [x.strip() for x in line.split("|")]
            taxid, parent_id, r = p[0], p[1], p[2]
            parent[taxid] = parent_id
            rank[taxid] = r
    name = {}
    with open(os.path.join(taxdump_dir, "names.dmp")) as f:
        for line in f:
            p = [x.strip() for x in line.split("|")]
            taxid, nm, cls = p[0], p[1], p[3]
            if cls == "scientific name":
                name[taxid] = nm
    return parent, rank, name

def phylum_for(taxid, parent, rank, name, max_hops=40):
    t = str(taxid)
    for _ in range(max_hops):
        if t not in parent:
            return None
        if rank.get(t) == "phylum":
            return name.get(t)
        nt = parent[t]
        if nt == t:
            return None
        t = nt
    return None
