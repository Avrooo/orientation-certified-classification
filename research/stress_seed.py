from replay import *
ref=pd.read_csv('jet_replay_events.csv'); rows=[]
for tag in ['R5','R6','P33','FHN']:
 r,qs,sp=get_archive(tag); pr=Proposer(make_F(tag)); expected=ref[ref.case==tag].set_index('index')
 for k,(a,q) in enumerate(zip(r,qs)):
  j=int(a['type']); targets=[('quarter',(3*q[0]+q[1])/4),('mid',(q[0]+q[1])/2),('three_quarter',(q[0]+3*q[1])/4),('coarse_gap_mid',(sp[k]+sp[k+1])/2)]
  for mode,z in targets:
   t=tick(); route='axis' if j else 'u'; reason=''; rec={};att=0
   try:
    x,att=pr.proposal((z,z),j,sp[k],sp[k+1])
    if x is None and not j:
     x,n=pr.proposal((z,z),j,sp[k],sp[k+1],True);att+=n;route='w'
    if x is None:raise ValueError('no proposal')
    rec=local_cert(pr,j,x,sp[k],sp[k+1]); target=expected.loc[k]; assert all(int(rec[key])==int(target[key]) for key in ('dr','dn','orientation'))
   except Exception as e:reason=repr(e)
   rows.append(dict(case=tag,index=k,type=j,mode=mode,seed_parameter=str(z),point_interval=q[0]==q[1],projection=route,attempts=att,success=not reason,reason=reason,elapsed_s=tick()-t,**{key:rec.get(key,'') for key in ('bits','norm','dr','dn','orientation')}))
 pd.DataFrame(rows).to_csv('seed_sensitivity.csv',index=False); print(tag,len(rows),sum(x['success'] for x in rows),flush=True)
