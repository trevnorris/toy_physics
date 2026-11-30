#!/usr/bin/env python3
"""Final saved-data pipeline. Invoke under the supplied guard; no physics replay."""
import argparse,subprocess,sys
from pathlib import Path
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--standalone-output',type=Path,required=True);a=p.parse_args();root=a.input.resolve();out=a.output.resolve();out.relative_to(root);out.mkdir(parents=True,exist_ok=True)
 commands=[[sys.executable,'calculations/b1_saved_data.py','--input','calculations/b1_config.json','--output','calculations/b1_results.json'],[sys.executable,'make_number_selection.py','--input','.','--output','number_selection.json'],[sys.executable,'assemble_provenance.py','--input','.','--output','.'],[sys.executable,'render_figures.py','--input','.','--output','figures'],[sys.executable,'prepare_numbers.py','--input','number_selection.json','--output','NUMBER_PROVENANCE.json','--tex-output','numbers.tex'],['bash','build.sh'],[sys.executable,'validate_package.py','--input','.','--output',str(out)],[sys.executable,'standalone_check.py','--input','.', '--output',str(a.standalone_output.resolve())]]
 for i,cmd in enumerate(commands):
  with (out/f'pipeline-{i+1}.log').open('w') as log:subprocess.run(cmd,cwd=root,stdout=log,stderr=subprocess.STDOUT,check=True)
 print('Saved-data pipeline and standalone check complete; no archived physics executed.',flush=True)
if __name__=='__main__':main()
