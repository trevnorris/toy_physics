"""Render with Poppler and record page byte identities independently of the PDF hashes."""
import argparse
import subprocess
from PIL import Image, ImageOps, ImageDraw
from common import ROOT, guard, item, read, require, write

def main():
    guard()
    parser=argparse.ArgumentParser()
    parser.add_argument("--record",action="store_true")
    args=parser.parse_args()
    out=ROOT/"visual";out.mkdir(exist_ok=True)
    pdfs=[ROOT/"manuscript.pdf",*sorted((ROOT/"figures").glob("*.pdf"))]
    groups=[]
    if not args.record:
        for old in [*out.glob("spread*.png"), *out.glob("manuscript-*.png")]:
            old.unlink()
    for pdf in pdfs:
        prefix=out/pdf.stem
        if not args.record:
            subprocess.run(["/usr/bin/pdftoppm","-r","110","-png",str(pdf),str(prefix)],check=True)
        imgs=sorted(out.glob(pdf.stem+"-*.png"),key=lambda p:int(p.stem.split("-")[-1]))
        require(len(imgs)==(read(ROOT/"build/BUILD_RESULT.json")["pages"] if pdf==pdfs[0] else 1),"page coverage")
        groups.append({"pdf":item(pdf),"pages":[item(p) for p in imgs]})
    if args.record:
        note=read(ROOT/"visual/inspection_notes.json")
        require(set(note)=={p["path"] for g in groups for p in g["pages"]},"missing inspection")
        for g in groups:
            for p in g["pages"]:
                require(note[p["path"]]["sha256"]==p["sha256"],"visual bytes changed")
                p["observation"]=note[p["path"]]["observation"]
        write(ROOT/"VISUAL_REVIEW.json",{"renderer":"Poppler pdftoppm at 110 dpi","documents":groups,"inspected_spreads":[item(p) for p in sorted(out.glob("spread*.png"))]})
    else:
        for start in range(0,len(groups[0]["pages"]),2):
            page_paths=groups[0]["pages"][start:start+2]
            sheets=[]
            for entry in page_paths:
                im=Image.open(ROOT/entry["path"]).convert("RGB");im.thumbnail((720,950))
                sheets.append(im)
            sheet=Image.new("RGB",(sum(i.width for i in sheets)+10,max(i.height for i in sheets)),"#dddddd")
            x=0
            for im in sheets:
                sheet.paste(im,(x,0));x+=im.width+10
            sheet.save(out/f"spread{start//2+1:02}.png")
if __name__=="__main__":
    main()

