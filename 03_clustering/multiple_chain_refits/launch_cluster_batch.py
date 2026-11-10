"""Bounded single-threaded R jobs. Private output, atomic aggregate progress."""
from pathlib import Path
import hashlib
import json
import os
import resource
import subprocess
import sys
import time
import fcntl

def dependency_decision(state, allow_failed=False):
    """Pure gate, also tested on synthetic dependency receipts."""
    if state.get('status')!='COMPLETED':return 'WAIT'
    if state.get('running',1)!=0 or state.get('pending',1)!=0:return 'BLOCK'
    if state.get('finished')!=state.get('total') or not state.get('total'):return 'BLOCK'
    if state.get('failed',0) and not allow_failed:return 'BLOCK'
    return 'RELEASE'

os.umask(0o077)
root=Path(sys.argv[1]); plan_path=Path(sys.argv[2])
plan=json.loads(plan_path.read_text())
out=root/'batches'/plan['batch_name'];out.mkdir(parents=True,exist_ok=False)
rscript=os.environ['SAKI_RSCRIPT']
code=Path(plan['runner'])
assert hashlib.sha256(code.read_bytes()).hexdigest()==plan['runner_sha256']
assert 1<=plan['concurrency']<=192
assert plan['memory_limit_gib']<=400
reserve=int(plan['per_job_reserve_gib']*1024**3)
mem_limit=int(plan['memory_limit_gib']*1024**3)
sampling_reserve=int(plan.get('sampling_reserve_gib',plan['per_job_reserve_gib'])*1024**3)
postprocess_slots=plan.get('postprocess_slots',plan['concurrency'])
env={**os.environ,'PATH':str(Path(rscript).parent)+':'+os.environ.get('PATH',''),
     'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1',
     'BLIS_NUM_THREADS':'1','VECLIB_MAXIMUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1',
     'R_NUM_THREADS':'1'}
pending=list(plan['jobs']);running={};finished=[];started=time.time()
granted=set()
phase='WAITING_DEPENDENCIES'

def rss_tree(pid):
    total=0;stack=[pid]
    while stack:
        p=stack.pop()
        try:
            txt=Path(f'/proc/{p}/status').read_text()
            for line in txt.splitlines():
                if line.startswith('VmRSS:'):total+=int(line.split()[1])*1024
            child=Path(f'/proc/{p}/task/{p}/children').read_text()
            stack.extend(map(int,child.split()))
        except (FileNotFoundError,ProcessLookupError):pass
    return total

def snapshot():
    state={'batch_name':plan['batch_name'],'pid':os.getpid(),'started_epoch':started,
      'elapsed_seconds':time.time()-started,'total':len(plan['jobs']),
      'pending':len(pending),'running':len(running),'finished':len(finished),
      'failed':sum(x['exit_code']!=0 for x in finished),
      'concurrency_limit':plan['concurrency'],'per_job_reserve_gib':plan['per_job_reserve_gib'],
      'sampling_reserve_gib':sampling_reserve/1024**3,'postprocessing':len(granted),
      'memory_limit_gib':plan['memory_limit_gib'],
      'current_job_rss_gib':sum(rss_tree(p.pid) for p,_,_,_ in running.values())/1024**3,
      'running_jobs':list(running),'completed_jobs':finished,
      'status':'COMPLETED' if not pending and not running else 'RUNNING','phase':phase,
      'convergence_verdict':False}
    tmp=out/'progress.tmp';tmp.write_text(json.dumps(state,indent=2)+'\n');tmp.replace(out/'progress.json')

snapshot()
dependencies=[(x,False) for x in plan.get('required_completed_batches',[])]+[(x,True) for x in plan.get('required_terminal_batches',[])]
dependency_receipts=[]
def blocked(reason):
    receipt={'reason':reason,'checked_epoch':time.time(),'no_jobs_started':not running and not finished}
    (out/'preflight_failed.json').write_text(json.dumps(receipt,indent=2)+'\n')
    snapshot();p=json.loads((out/'progress.json').read_text());p['status']='PREFLIGHT_FAILED'
    (out/'progress.json').write_text(json.dumps(p,indent=2)+'\n')
    raise SystemExit(reason)
for dependency,allow_failed in dependencies:
    while True:
        dep_path=root/'batches'/dependency/'progress.json'
        dep=json.loads(dep_path.read_text()) if dep_path.exists() else {}
        decision=dependency_decision(dep,allow_failed)
        if decision=='BLOCK':blocked(f'Dependency {dependency} incomplete or failed preflight')
        if decision=='RELEASE':
            allowed=plan.get('allowed_terminal_failure_errors',[])
            retained=[]
            for job in dep.get('completed_jobs',[]):
                if job['exit_code']==0:continue
                p=root/'runs'/job['job']/'status.json'
                s=json.loads(p.read_text()) if p.exists() else {}
                if s.get('status')!='FAILED' or s.get('error','').strip() not in allowed:
                    blocked(f'Unreviewed dependency failure in {job["job"]}; no jobs started')
                retained.append({'job':job['job'],'error':s['error'],'failure_retained':True})
            if len(retained)!=dep.get('failed',0):blocked('Dependency failure count does not match records')
            dependency_receipts.append({'batch':dependency,'allow_reviewed_failures':allow_failed,'retained_failures':retained})
            break
        snapshot()
        (out/'waiting_for_preflight.json').write_text(json.dumps({'dependency':dependency,'checked_epoch':time.time()}))
        time.sleep(30)
for item in plan.get('launch_integrity_files',[]):
    p=Path(item['path'])
    if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest()!=item['sha256']:
        blocked('Launch integrity file hash changed: '+str(p))
(out/'preflight_released.json').write_text(json.dumps({'released_epoch':time.time(),'dependencies':dependency_receipts},indent=2)+'\n')
resource_lock=None
if plan.get('shared_sampling_resource_lock'):
    resource_lock=(root/'sampling_resource.lock').open('a')
    phase='WAITING_RESOURCE_LOCK'
    while True:
        try:fcntl.flock(resource_lock,fcntl.LOCK_EX|fcntl.LOCK_NB);break
        except BlockingIOError:snapshot();time.sleep(30)
    (out/'resource_lock_acquired.json').write_text(json.dumps({'epoch':time.time(),'pid':os.getpid()}))
phase='EXECUTING'
while pending or running:
    for name,(proc,log,start,job) in list(running.items()):
        status=proc.poll()
        if status is not None:
            log.close();finished.append({'job':name,'exit_code':status,'elapsed_seconds':time.time()-start,
                'spec':job['spec'],'profile':job['profile'],'chain':job['chain']})
            del running[name]
            granted.discard(name)
    if plan.get('postprocess_semaphore',False):
        for name,(proc,log,start,job) in running.items():
            ready=root/'runs'/name/'ready_for_postprocess.json'
            reserved=len(running)*sampling_reserve+(len(granted)+1)*(reserve-sampling_reserve)
            if name not in granted and ready.exists() and len(granted)<postprocess_slots and reserved<=mem_limit:
                grant=ready.parent/'postprocess_granted.json'
                with grant.open('x') as f:json.dump({'granted_epoch':time.time(),'launcher_pid':os.getpid()},f)
                granted.add(name)
    stop=(out/'stop_after_active.request').exists()
    # Reserve each running task's entire measured bound, rather than its small startup RSS.
    while pending and len(running)<plan['concurrency'] and \
            (len(running)+1)*sampling_reserve+len(granted)*(reserve-sampling_reserve)<=mem_limit and not stop:
        job=pending.pop(0);name=job['name'];log=(out/(name+'.log')).open('x')
        def limit_address_space():
            resource.setrlimit(resource.RLIMIT_AS,(reserve,reserve))
        cmd=['/usr/bin/time','-v','-o',str(out/(name+'.resources.txt')),
             rscript,'--vanilla',str(code),str(root),job['spec'],str(job['chain']),job['profile']]
        proc=subprocess.Popen(cmd,env=env,stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,
                              preexec_fn=limit_address_space)
        running[name]=(proc,log,time.time(),job)
    # Enforce the total observed RSS limit across this batch before starting more work.
    actual=sum(rss_tree(p.pid) for p,_,_,_ in running.values())
    if actual>mem_limit:
        # Keep source/outputs, and stop only this batch's tasks rather than exceeding the author's limit.
        for proc,_,_,_ in running.values():
            children=Path(f'/proc/{proc.pid}/task/{proc.pid}/children')
            try:
                for child in children.read_text().split():os.kill(int(child),15)
            except (FileNotFoundError,ProcessLookupError):pass
            proc.terminate()
        (out/'memory_limit_exceeded.json').write_text(json.dumps({'rss_bytes':actual,'limit_bytes':mem_limit}))
        pending=[]
    if stop and not running:
        snapshot();break
    snapshot()
    if pending or running:time.sleep(5)
snapshot()
