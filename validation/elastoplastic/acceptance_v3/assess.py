"""Assess explicit review evidence; never infer completion from a last root."""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'source/elastic_bem_unified'))
from elasticbem.acceptance_v3 import assess_feature


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--phase',required=True)
    parser.add_argument('--feature',required=True)
    parser.add_argument('--evidence',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    policy=read(ROOT/'docs/elastoplastic_bem/p8_p19_validation_policy_v3.json')
    srm=read(ROOT/'docs/elastoplastic_bem/p8_srm_acceptance_v2.json')
    result=assess_feature(args.phase,args.feature,read(args.evidence),policy,srm)
    with args.output.open('x',encoding='utf-8',newline='\n') as stream:
        json.dump(result,stream,ensure_ascii=False,indent=2,allow_nan=False)
        stream.write('\n')


if __name__=='__main__':main()
