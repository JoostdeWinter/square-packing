"""Cross-check the handovers of the three certificate sets, using full rows."""
import csv, sys
from pathlib import Path
from symmetry import parse, digest, reference, need
import zipfile
from collections import Counter
def route(spec,out):
    reference(spec/'v3/assignments.txt')
    with zipfile.ZipFile('W1a_coverage_check.zip') as archive:
        frozen={parse(x) for x in archive.read('w1a/results/survivors.txt').splitlines()}
    need(len(frozen)==403,'403 rows')
    owners={}
    rows=(spec/'v3/assignments.txt').read_bytes().splitlines()
    info={parse(row,True):idx for idx,row in enumerate(rows,1)}
    need(frozen<=info.keys(),'outside reference')
    carry=rows
    for group,n in zip(('v3','37-cases','11-cases'),(8363,26,11)):
        folder=spec/group
        lines=(folder/'assignments.txt').read_bytes().splitlines()
        proofs=(folder/'proofs.txt').read_bytes().splitlines()
        need(lines==carry and len(lines)==len(proofs),'line handoff '+group)
        more=[]
        if group!='v3':
            catalog=list(csv.DictReader((folder/'cases.csv').read_text().splitlines()))
            need(len(catalog)==len(lines),'catalog length')
        for j,(row,proof) in enumerate(zip(lines,proofs),1):
            a,b,v=key=parse(row,True)
            orig=info[key]
            need(proof.strip(),'blank proof')
            if group!='v3':
                r=catalog[j-1]
                need(int(r['line'])==j and int(r['original_row'])==orig and r['mask_pair']==f'{a}_{b}' and r['assignment_id']==digest(v)[:16] and (r['result']=='open')==(proof.strip()==b'-'),f'bad case {group} {j}')
            if proof.strip()==b'-':
                more.append(row)
            else:
                need(key not in owners,'duplicate owner')
                owners[key]=(group,j)
        need(len(lines)-len(more)==n,'wrong claimed count')
        carry=more
    need(not carry and set(owners)==set(info),'incomplete handover')
    header=['reference_row','mask_pair','blue_sha256_16','certificate_group','certificate_line','in_frozen_403']
    for name,want in [('targets.csv',set(info)),('priority403.csv',frozen)]:
        print(name,Counter(owners[k][0] for k in want))
        with (out/name).open('w',newline='') as f:
            writer=csv.writer(f,lineterminator='\n'); writer.writerow(header)
            for k,orig in info.items():
                a,b,v=k
                if k in want:writer.writerow([orig,f'{a}_{b}',digest(v)[:16],*owners[k],int(k in frozen)])
    print('11-case reference lines within U:',sorted(info[k] for k in frozen if owners[k][0]=='11-cases'))
if __name__=='__main__':route(Path(sys.argv[1]),Path(sys.argv[2]))
