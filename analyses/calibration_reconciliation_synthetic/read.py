import json, pathlib
D=pathlib.Path(__file__).resolve().parent; r=json.load(open(D/'out/recon.json'))
NU=[f'{0.30+0.05*i:.2f}' for i in range(10)]; m=lambda x: sum(x)/len(x)
o={'plan_reading':{},'means':{},'ranges':{},'lesion_reach':{}}
for s in ('W','P2b'):
    for g in ('P1','P2'):
        b=lambda t,ns: [r[s][f'{g}|{t}|nu{n}']['between'] for n in ns]
        mid=['0.45','0.50','0.55','0.60']
        o['plan_reading'][f'{s}|{g}']=dict(B_true_minus_fitted=m(b('TRUE',mid))-m(b('FITTED',mid)), A_true_045_minus_060=b('TRUE',['0.45'])[0]-b('TRUE',['0.60'])[0])
    for t in ('TRUE','FITTED','FOLLOW'):
        for nm,G in (('diffuse',('P1','P2','P4')),('lesion',('P5','P6'))):
            w=[r[s][f'{g}|{t}|nu{n}'][q] for g in G for q in ('within72','within102') for n in NU]
            c=[m([r[s][f'{g}|{t}|nu{n}'][q] for n in NU]) for g in G for q in ('within72','within102')]
            bt=[m([r[s][f'{g}|{t}|nu{n}']['between'] for n in NU]) for g in G]
            o['means'][f'{s}|{t}|{nm}']=dict(within_mean_min=min(c),within_mean_max=max(c),between_mean_min=min(bt),between_mean_max=max(bt)); o['ranges'][f'{s}|{t}|{nm}']=(min(w),max(w))
        v=[1.22*r[s][f'P6|{t}|nu{n}']['within72'] for n in NU]; o['lesion_reach'][f'{s}|{t}']=dict(mean=m(v),min=min(v),max=max(v),deficit=1.124,levels_reaching=sum(x>=1.124 for x in v))
json.dump(o,open(D/'out/reading.json','w'),indent=1)
for k,v in o.items():
    print('==',k)
    for a,b in v.items(): print(a,{x:round(y,3) for x,y in b.items()} if isinstance(b,dict) else tuple(round(y,3) for y in b))
