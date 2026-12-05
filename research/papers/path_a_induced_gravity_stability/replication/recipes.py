from pathlib import Path
import json
TOOLS="software/stage1_solver/tools/"
PREFIX={"A1":"path_a_stage1_a1","A3a":"path_a_stage3_a3a"}
RECIPES=json.loads(Path(__file__).with_name("RECIPES.json").read_bytes())
