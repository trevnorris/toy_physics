"""Count all physical upper-half-plane poles of each massless composite population."""
import json
from path_a_stage3_a3a_common import Ledger,DATA,PREFIX
from path_a_stage3_a3a_bank import Adaptive
out=Ledger("composite_global")
for line in (DATA/(PREFIX+"_axis_composite.jsonl")).read_text().splitlines():
    row=json.loads(line);case=row["case"]
    model=Adaptive(case)
    counts=model.global_counts([len(x["euclidean_Q2"]) for x in row["channels"]])
    out.emit("global",case=case,channels=counts,bank_pieces=model.pieces)
    model.at.cache_clear();model.arc.cache_clear()
