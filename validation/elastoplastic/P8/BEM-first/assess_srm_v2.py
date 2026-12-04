"""Assess a structured SRM evidence file under the repository's v2 policy."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))
from elasticbem.srm_acceptance import assess_srm


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=['Case1','Case2','Case3','Case4'],required=True)
    parser.add_argument('--evidence',type=Path,required=True)
    parser.add_argument('--policy',type=Path,default=ROOT/'docs/elastoplastic_bem/p8_srm_acceptance_v2.json')
    parser.add_argument('--out',type=Path)
    args=parser.parse_args()
    evidence=json.loads(args.evidence.read_text(encoding='utf-8'))
    policy=json.loads(args.policy.read_text(encoding='utf-8'))
    result=assess_srm(args.case,evidence,policy)
    result['input_hashes']={str(p):hashlib.sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest() for p in (args.evidence,args.policy)}
    text=json.dumps(result,indent=2,allow_nan=False)+'\n'
    if args.out:
        args.out.parent.mkdir(parents=True,exist_ok=True)
        args.out.write_text(text,encoding='utf-8',newline='\n')
    else:print(text,end='')


if __name__=='__main__':main()
