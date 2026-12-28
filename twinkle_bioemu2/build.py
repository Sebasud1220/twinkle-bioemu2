"""Generate all Twinkle compositions, canonical residue maps and non-overlapping seeds.
Uses the standard library. No network requests, alignments or model calls.
"""
from pathlib import Path
from hashlib import sha256
import csv
import json
import itertools
import argparse

ROOT = Path(__file__).resolve().parent
GENERATED = ROOT / 'generated'
CODES = {'none':'', 'ATP':'ATP','GTP':'GTP','UTP':'UTP','CTP':'CTP',
         'dATP':'DTP','dGTP':'DGT','dTTP':'TTP','dCTP':'DCP'}
DELETIONS = {
    'DeltaCTT': (623,684,'KNSLTFSIPPKNKARLKKIKDDTGPVAKKPSSGKKGATTQNSEICSGQAPTPDQPDTSKRSK'),
    'DeltaTail': (633,684,'KNKARLKKIKDDTGPVAKKPSSGKKGATTQNSEICSGQAPTPDQPDTSKRSK'),
    'DeltaCap': (623,632,'KNSLTFSIPP'),
    'DeltaPP': (631,632,'PP'),
}
SUBS = {'PPGG':['P631G','P632G'], 'K623A':['K623A'], 'L626A':['L626A'],
        'F628A':['F628A'], 'Double':['F621A','F628A'],
        'Triple':['F617A','F621A','F628A']}
CORE = ['WT','DeltaCTT','DeltaTail','DeltaCap','PPGG','DeltaPP','DeltaZBD','DeltaPrimase','K623A']
EXT = ['L626A','F628A','Double','Triple']
LENGTHS = [653,591,601,643,653,651,514,318,653,653,653,653,653]
EXPECTED = {
 'WT':'84653bcf45eb1ab5bb47215be77d1d6f3468a272360bdeda800ba7cdc9be3e73',
 'DeltaPrimase':'881ae28a2721c80c8f694bbb97f603f6cbddbe2bb2ffeb2346847d1912aeca13',
 'Top_Unwind_T':'fd4824418fd5adfd090996f861b4a0812352a685a832ae2026c0a28f006f9448',
 'Bottom_Unwind_T':'bd59cd5b046c1aef1c5fd4d500150f3830ba3c734e5359e0745ad88ceb1be923'}
def check(ok,msg):
    if not ok: raise ValueError(msg)

def digest(text):
    return sha256(text.encode()).hexdigest()

def inputs():
    data={}
    for record in (ROOT/'inputs/sequences.fasta').read_text().split('>')[1:]:
        head,*lines=record.splitlines()
        data[head.split()[0]]=''.join(lines).strip()
    check({k:digest(v) for k,v in data.items()}==EXPECTED, 'Changed source sequence')
    w,dp,t,b=[data[k] for k in EXPECTED]
    check(len(w)==653 and w[621-32:633-32]=='FNKNSLTFSIPP','WT numbering')
    check(dp=='M'+w[376-32:]+'LEHHHHHH','Check primase sequence including tags')
    check((len(t),len(b))==(50,60) and t[:30]=='T'*30,'Fork lengths')
    check(t[-20:].translate(str.maketrans('ACGT','TGCA'))[::-1]==b[:20],'Duplex mismatch')
    return w,dp,t,b

def construct(name):
    wt,dp,_,_=inputs()
    pos=list(range(32,685))
    changes={}
    desc='32-684'
    if name in DELETIONS:
        lo,hi,literal=DELETIONS[name]
        check(wt[lo-32:hi-31]==literal,f'{name} deletion mismatch')
        pos=[i for i in pos if i<lo or i>hi]
        desc=f'del {lo}-{hi}'
    elif name=='DeltaZBD':
        pos=list(range(171,685))
        desc='171-684'
    elif name=='DeltaPrimase':
        return dp,[None]+list(range(376,685))+[None]*8,'M + 376-684 + LEHHHHHH'
    elif name in SUBS:
        for edit in SUBS[name]:
            idx=int(edit[1:-1])
            check(wt[idx-32]==edit[0],edit)
            changes[idx]=edit[-1]
        desc='/'.join(SUBS[name])
    else: check(name=='WT',name)
    seq=''.join(changes.get(i, wt[i-32]) for i in pos)
    if name=='DeltaCap': check('FNKNKARL' in seq and pos[pos.index(622)+1]==633,'Cap junction')
    if name=='DeltaPP': check('FSIKNKARL' in seq and pos[pos.index(630)+1]==633,'PP junction')
    return seq,pos,desc

def entities(seq,nt,dna,top,bottom):
    result=[dict(entity_type='protein',sequence=seq,asym_ids=list('ABCDEF'))]
    if dna=='fork':
        result += [dict(entity_type='dna',sequence=s,asym_ids=[i]) for i,s in zip('GH',[top,bottom])]
    if nt!='none':
        result += [dict(entity_type='ligand',ccd_code=code,asym_ids=list(ids))
                   for code,ids in [(CODES[nt],'IJKLMN'),('MG','OPQRST')]]
    return result

def writecsv(path,rows):
    with path.open('w',newline='') as fh:
        writer=csv.DictWriter(fh,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def generate(folder=GENERATED):
    _,_,top,bottom=inputs()
    (folder/'systems').mkdir(parents=True,exist_ok=True)
    (folder/'fasta').mkdir(exist_ok=True)
    catalog,locs,plan=[],[],[]
    for nm,expected in zip(CORE+EXT,LENGTHS):
        seq,ids,desc=construct(nm)
        check(len(seq)==len(ids)==expected,nm+' length')
        group='experimental' if nm in CORE else 'model_only'
        catalog.append(dict(construct=nm,panel=group,edit=desc,length=len(seq),sha256=digest(seq)))
        (folder/'fasta'/f'{nm}.fasta').write_text(f'>{nm}\n{seq}\n')
        for j,(aa,num) in enumerate(zip(seq,ids),1):
            locs.append(dict(construct=nm,chain_position=j,human_position=num,aa=aa,
                         region='non_native' if num is None else 'cap' if 623<=num<=632
                         else 'distal_tail' if num>=633 else 'upstream'))
        for nt,dna in itertools.product(CODES,('noDNA','fork')):
            name=f'{nm}__{nt}__{dna}'
            # JSON is a YAML subset. Quote every identifier to avoid YAML 1.1 boolean coercion.
            system=json.dumps({'entities':entities(seq,nt,dna,top,bottom)},indent=2)+'\n'
            rel=f'systems/{name}.yaml'
            (folder/rel).write_text(system)
            base=1000000+len(plan)*10000
            plan.append(dict(system=name,panel=group,construct=nm,nt=nt,dna=dna,
                  ccd=CODES[nt],nt_count=6 if CODES[nt] else 0,mg_count=6 if CODES[nt] else 0,
                  protein_residues=6*len(seq),dna_bases=110 if dna=='fork' else 0,
                  path=rel,sha256=digest(system),seed_base=base,screen=20,additional=180))
    check(len(plan)==234 and len(set(r['system'] for r in plan))==234,'matrix')
    check(len(set(r['sha256'] for r in plan))==len(plan),'duplicate compositions')
    writecsv(folder/'constructs.csv',catalog)
    writecsv(folder/'residue_map.csv',locs)
    writecsv(folder/'conditions.csv',plan)
    return plan

def verify():
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        plan=generate(d)
        paths={p.relative_to(d) for p in d.rglob('*') if p.is_file()}
        check(paths=={p.relative_to(GENERATED) for p in GENERATED.rglob('*') if p.is_file()},
              'Generated files missing or unexpected')
        for p in paths: check((d/p).read_bytes()==(GENERATED/p).read_bytes(),str(p))
    return plan

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--check',action='store_true')
    p.add_argument('--parse',action='store_true',help='Validate with installed BioEmu2, no sampling')
    args=p.parse_args()
    rows=verify() if args.check else generate()
    if args.parse:
        from bioemu2 import System
        for r in rows:
            s=System.from_yaml(GENERATED/r['path'])
            n=6+int(r['nt_count'])+int(r['mg_count'])+2*(r['dna']=='fork')
            check(len(s.chain_ids)==len(set(s.chain_ids))==n,r['system'])
    print('OK | 13 sequences | 234 systems | 162 experimental + 72 model-only | 20 then +180 draws each')
