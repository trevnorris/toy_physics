"""Build a deterministic flat ZIP of the post-fix publication and its source companion."""
import argparse
import hashlib
from pathlib import Path, PurePosixPath
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from support import HERE,PAPER,guard,read,require,digest,write
import json

PUBLICATION_SHA256="3d80073375b7291c238afb7a1b7779aa40984cf5d47c92f948b2bc4f15b13cb9"
PUBLICATION_INDEX="501f0468cd62136d38a93bf205a70a6a6aa030debd010baf154a0fe0cdd3389f"
SOURCES="sources"
FILES="""README.md START.md SOURCES.json GUIDE.json AUDIT.json ANALYTIC_RESULTS.json requirements-derivations.txt support.py recipes.py reader.py freeze_sources.py derive.py audit.py rebuild.py bundle.py record_test.py""".split()
def h(data):return hashlib.sha256(data).hexdigest()
def safe(name):
    return (name and not PurePosixPath(name).is_absolute() and ".." not in PurePosixPath(name).parts
            and "\\" not in name and "\n" not in name and PurePosixPath(name).as_posix()==name)
def release_members():
    upstream=PAPER/"release/paper6-round2.zip"
    if upstream.exists():
        require(digest(upstream)==PUBLICATION_SHA256,"publication distribution changed")
        with ZipFile(upstream) as z:
            index=z.read("DISTRIBUTION_INDEX.json");members={p:z.read(p) for p in z.namelist()}
    else:
        index=(PAPER/"DISTRIBUTION_INDEX.json").read_bytes()
        require(h(index)==PUBLICATION_INDEX,"publication index changed")
        members={p:(PAPER/p).read_bytes() for p in json.loads(index)}
        members["DISTRIBUTION_INDEX.json"]=index
    require(h(index)==PUBLICATION_INDEX,"publication member index")
    index_rows=json.loads(index)
    require(set(members)==set(index_rows)|{"DISTRIBUTION_INDEX.json"} and
        all(h(members[p])==sha for p,sha in index_rows.items()),"publication members")
    payload={"paper/"+k:v for k,v in members.items()}
    payload["README.md"]=(HERE/"START.md").read_bytes()
    for name in FILES:
        payload["replication/"+name]=(HERE/name).read_bytes()
    for row in read(HERE/"SOURCES.json")["files"]:
        where=row["location"]
        if where.startswith("replication/"):
            payload[where]=(HERE/where.split("/",1)[1]).read_bytes()
        require(h(payload[where])==row["sha256"],where)
    require(all(safe(p) for p in payload),"unsafe member")
    payload["SHA256SUMS"]="".join(h(v)+"  "+k+"\n" for k,v in sorted(payload.items())).encode()
    return payload

def extract(archive,target):
    target.mkdir(parents=True,exist_ok=False)
    with ZipFile(archive) as z:
        sums=z.read("SHA256SUMS")
        fields=[line.split("  ",1) for line in sums.decode().splitlines()]
        names={p for _,p in fields}
        require(len(names)==len(fields)==len(z.namelist())-1 and set(z.namelist())==names|{"SHA256SUMS"},"membership")
        for sha,p in fields+[[h(sums),"SHA256SUMS"]]:
            require(safe(p) and z.getinfo(p).external_attr>>16==0o100644,p)
            dest=target/p;dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(z.read(p));require(digest(dest)==sha,p)
    return len(names)+1

def main():
    guard()
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("output",type=Path)
    parser.add_argument("--extract",type=Path)
    args=parser.parse_args()
    payload=release_members()
    with ZipFile(args.output,"w") as z:
        for name,data in sorted(payload.items()):
            info=ZipInfo(name,(2026,12,5,0,0,0));info.external_attr=0o100644<<16
            z.writestr(info,data,compress_type=ZIP_DEFLATED,compresslevel=9)
    if args.extract:extract(args.output,args.extract)
    args.output.with_suffix(".zip.sha256").write_text(digest(args.output)+"  "+args.output.name+"\n")
    print(len(payload),"members;",digest(args.output))
if __name__=="__main__":main()
