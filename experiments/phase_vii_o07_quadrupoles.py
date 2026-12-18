"""Quadrupole controls at a fixed O01 carrier and at each leaky pole."""
from pathlib import Path
import argparse
from .phase_vii_o07 import read, EOS, Star, Channel, low_pole, packet, records, RESULTS


def control(folder):
    dest = folder/'quadrupoles.csv'
    if dest.exists():
        raise FileExistsError(dest)
    base = next(float(r['omega']) for r in read(RESULTS/'phase_vii/turning.csv')
                if r['name']=='middle')
    data = [r for r in read(folder/'modes.csv') if r['ell']=='2']
    inv = read(folder/'inverse.csv')
    table = []
    for i,r in enumerate(data+inv):
        t = Star(EOS(float(r['s']),float(r['b'])),float(r['pc']))
        ch = Channel(t,2)
        w = low_pole(ch)
        for drive,offset in [('O01',base-w.real),('own',0.)]:
            stats,_ = packet(ch,w,detune=offset,volume=True)
            table.append(dict(kind='grid' if i<len(data) else 'inverse',s=t.eos.s,
                              b=t.eos.b,pc=t.pc,C=t.C,ell=2,drive=drive,
                              carrier=w.real+offset,tau=-.5/w.imag,Q=-.5*w.real/w.imag,
                              **stats))
        if i%12==0:
            print('Completed pairs',i+1,flush=True)
    records(dest,table)
    print('Total',len(table))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    control(p.parse_args().folder)
