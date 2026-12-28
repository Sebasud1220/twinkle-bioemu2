"""One condition per process or torchrun group. Dry run unless --execute is given."""
import argparse, json, math, os, time, sys
from pathlib import Path
from hashlib import sha256
from build import verify, GENERATED, ROOT, check

STAGES={'smoke':(0,1,2),'screen':(1,4,5),'extend':(5,4,45)}
def blocks(row,stage):
    first,count,n=STAGES[stage]
    return [(int(row['seed_base'])+1000*i,n) for i in range(first,first+count)]

def filehash(f):
    h=sha256()
    with f.open('rb') as handle:
        for b in iter(lambda:handle.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('system',help='ID in generated/conditions.csv')
    p.add_argument('stage', choices=STAGES)
    p.add_argument('--msa-dir',type=Path,default=ROOT/'alignments')
    p.add_argument('--out',type=Path,default=ROOT/'runs')
    p.add_argument('--batch',type=int,default=1)
    p.add_argument('--checkpoint',type=Path,help='Local BioEmu2 checkpoint')
    p.add_argument('--revision',help='Installed BioEmu2 Git commit')
    p.add_argument('--execute',action='store_true')
    a=p.parse_args()
    rows={r['system']:r for r in verify()}
    check(a.system in rows,'Unknown system')
    row=rows[a.system]
    system_file=GENERATED/row['path']
    alignment=a.msa_dir/(row['construct']+'.a3m')
    jobs=blocks(row,a.stage)
    check(1<=a.batch<=jobs[0][1],'Invalid batch size')
    world=int(os.environ.get('WORLD_SIZE','1'))
    rank=int(os.environ.get('RANK','0'))
    check(world==1 or (world>=4 and math.isqrt(world)**2==world),'Need 1 or a square grid of >=4 GPUs')
    if not a.execute:
        if rank==0: print(json.dumps(dict(system=a.system,stage=a.stage,blocks=jobs,local_msa=alignment.is_file(),gpu_count=world,executed=False)))
        return
    check(sys.platform.startswith('linux'),'Linux GPU host required')
    check(alignment.is_file(),'Supply local alignment '+str(alignment))
    check(a.revision and a.checkpoint and a.checkpoint.is_file(),'Specify --checkpoint and --revision for reproducibility')
    import torch
    import bioemu2 as bio
    check(torch.cuda.is_available(),'CUDA device required')
    system=bio.System.from_yaml(system_file)
    common=dict(system=a.system,system_hash=row['sha256'],msa_hash=filehash(alignment),
                revision=a.revision,checkpoint_hash=filehash(a.checkpoint),
                batch=a.batch,world=world,mode='equilibrium',sampler='edm',precision='bf16-mixed',
                torch=str(torch.__version__),runner_hash=filehash(Path(__file__)))
    parent=a.out/a.system
    def complete(d,meta):
        info=d/'done.json'
        if not info.is_file(): return False
        record=json.loads(info.read_text())
        check(record['settings']==meta,'Inputs changed. Use a new --out directory.')
        for n,h in record['hashes'].items():
            check(filehash(d/n)==h,f'Output mismatch in {d}')
        return True
    def tasks():
        if a.stage=='extend':
            for seed,n in blocks(row,'screen'):
                d=parent/'screen'/str(seed)
                check(complete(d,dict(common,seed=seed,n=n,stage='screen')),'Complete matched screen first')
        todo=[]
        for seed,n in jobs:
            d=parent/a.stage/str(seed)
            meta=dict(common,seed=seed,n=n,stage=a.stage)
            if not complete(d,meta): todo.append((d,meta))
        return todo
    def save(traj,d,meta,start):
        check(traj.n_frames==meta['n'],'Unexpected frame count')
        phys=bio.check_physicality(traj,system=system)
        check(phys.checked and len(phys.passed)==meta['n'],'Missing protein checks')
        bio.save_frames(traj,d,physicality=phys)
        hashes={f:filehash(d/f) for f in ['samples.xtc','topology.cif','physicality.json']}
        record=dict(settings=meta,hashes=hashes,protein_pass=int(sum(phys.passed)),
                    block_seconds=round(time.monotonic()-start,3),
                    device=torch.cuda.get_device_name(),peak_allocated_bytes=torch.cuda.max_memory_allocated())
        tmp=d/'done.tmp'
        tmp.write_text(json.dumps(record,indent=2)+'\n')
        tmp.replace(d/'done.json')
        print(a.system,a.stage,meta['seed'],record['protein_pass'],'of',meta['n'],'protein pass',flush=True)
    def run(cp=None,dist=None):
        if dist:
            queue=[tasks() if rank==0 else None]
            dist.broadcast_object_list(queue,src=0)
            todo=queue[0]
        else:
            todo=tasks()
        if not todo: return
        msa=bio.get_msa(system,source=alignment) if rank==0 else None
        start=time.monotonic()
        if cp:
            model=cp.load_model(checkpoint_path=a.checkpoint,precision='bf16-mixed')
            trunk=model.embed(system,msa=msa,mode='equilibrium')
        else:
            model=bio.load_model(checkpoint_path=a.checkpoint,precision='bf16-mixed')
            session=bio.EmuSession(system,model=model,mode='equilibrium',msa=msa)
        for d,meta in todo:
            if rank==0:
                # Never mix partial output or competing writers. Archive failed blocks before retrying.
                d.mkdir(parents=True,exist_ok=False)
                (d/'request.json').write_text(json.dumps(meta,indent=2)+'\n')
            if dist: dist.barrier()
            opts=dict(num_samples=meta['n'],batch_size=a.batch,seed=meta['seed'])
            if cp:
                tr=cp.sample_with_embeddings(system,trunk,model=model,sampler=bio.EDMSampler(),**opts)
            else:
                tr=session.sample(sampler='edm',**opts)
            if rank==0: save(tr,d,meta,start)
            if dist: dist.barrier()
            del tr
            start=time.monotonic()
    if world==1:
        run()
    else:
        import torch.distributed as dist
        from bioemu2.context_parallel import api as cp
        with cp.session(): run(cp,dist)
if __name__=='__main__': main()
