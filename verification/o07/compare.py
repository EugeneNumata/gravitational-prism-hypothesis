"""Only this comparison stage has access to the archived O07 results."""
import csv
import json
from pathlib import Path
import argparse


def load(folder,key):
    with (folder/(key+'.csv')).open() as f:
        return list(csv.DictReader(f))


def save(out,key,data):
    with (out/(key+'.csv')).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=data[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)


def index(rows,key):
    tab = {key(r):r for r in rows}
    if len(tab)!=len(rows):
        raise ValueError('duplicate keys')
    return tab


def compare(ref,out):
    stats=[]
    def check(label,observed,source,key,absolute=(),relative=(),exact=()):
        a,b=index(observed,key),index(source,key)
        if set(a)!=set(b):
            raise ValueError((label,set(a)^set(b)))
        for fields,kind in [(absolute,'absolute'),(relative,'relative'),(exact,'mismatches')]:
            for field in fields:
                errors={}
                for i in a:
                    x,y=a[i][field],b[i][field]
                    if kind=='mismatches':
                        errors[i]=int(x!=y)
                    elif x or y:
                        val=abs(float(x)-float(y))
                        errors[i]=val/abs(float(y)) if kind=='relative' else val
                worst=max(errors,key=errors.get)
                delta=sum(errors.values()) if kind=='mismatches' else errors[worst]
                stats.append(dict(sample=label,metric=field,comparison=kind,count=len(errors),
                                  discrepancy=delta,at=repr(worst),archived=b[worst][field],
                                  regenerated=a[worst][field]))
                print(label,field,kind,delta)
    def family(r):
        return (float(r['s']),float(r['b']))
    def star(r):
        return family(r)+(float(r['pc']),)
    def mode(r):
        return star(r)+(int(r['ell']),)
    check('background',load(out,'stars'),load(ref,'stars'),star,('C','radial2','gap2'),
          ('M','R'),('ok',))
    check('stability',load(out,'limits'),load(ref,'limits'),family,('radial_zero_pc',))
    check('poles',load(out,'modes'),load(ref,'modes'),mode,('floor','peak'),
          ('omega','gamma','tau','Q'),('subbarrier','target'))
    check('inverse',load(out,'inverse'),load(ref,'inverse'),family,('pc','C','tau','radial2'),
          ('omega','Q'))
    def pulse(r):
        kind=r.get('kind',r.get('group'))
        return (kind,r.get('drive','own'),int(r['ell']))+(family(r) if kind=='inverse' else star(r))
    waves=load(out,'packets')
    for l,orig in [('2','quadrupoles'),('high','excitation')]:
        current=[r for r in waves if (r['ell']=='2')==(l=='2')]
        check(orig,current,load(ref,orig),pulse,('E100','E300','E1000'))
    check('controls',[r for r in load(out,'controls') if r['n']=='64'],
          [r for r in load(ref,'packets') if r['case']=='example' and
           r['variant'] in ('base','short','long','detuned')],lambda r:r['variant'],
          ('E100','E300','E1000'))
    if (out/'o01.csv').exists():
        check('original four',load(out,'o01'),load(ref,'o01'),
              lambda r:(float(r['fraction']),float(r['taper'])),('tau',))
    save(out,'comparison',stats)
    return stats


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('archive',type=Path)
    p.add_argument('regenerated',type=Path)
    args=p.parse_args()
    compare(args.archive,args.regenerated)
