"""Exploratory follow-up to the preselected tilt. Keep the selected geometry fixed."""
import json
import numpy as np
from scipy.special import jv
from gph.common.experiment import records
from gph.earth_gw_core.lensing import radial, disk, hop
from experiments.phase_iv import PROBE, D, RE, receiver, stacks, analytic_point


def angular_scan(w, designs, offsets, level):
    # Reuse each radial transfer matrix across source positions and geometries.
    dz, end = .45, 1.10
    y, weights = receiver(16)
    r, area = radial(w,level,7.,spacing=dz)
    screens = np.array([[np.exp(-1j*w*disk(r,a,b)/5) for a,b in seq]
                        for seq in designs.values()])
    chirp = np.exp(.5j*w*r*r/end)
    shape = (len(r),len(designs)+1,len(offsets))
    received = np.zeros(shape[1:])
    for mode in range(19):
        start = chirp[:,None]*jv(mode,2*w/end*np.outer(r,offsets))/end
        fields = np.broadcast_to(start[:,None,:],shape).copy()
        kernel = hop(w,dz,r,area,mode)
        for k in range(5):
            fields[:,:-1] *= screens[:,k,:].T[:,:,None]
            if k<4:
                fields = (kernel@fields.reshape(len(r),-1)).reshape(shape)
        last = jv(mode,2*w/end*np.outer(y,r))*(area*chirp)
        amplitude = 4*w/end*(last@fields.reshape(len(r),-1))
        received += (1 if mode==0 else 2)*(weights@abs(amplitude)**2).reshape(shape[1:])
        if mode == 12:
            partial = received.copy()
    return received, partial


def point_average(w, offsets):
    # Direct Cartesian displacement over polar receiver nodes, including disks crossing the axis.
    r, weights = receiver(12)
    angle = np.arange(32)*2*np.pi/32
    return np.array([weights@analytic_point(w,abs(r[:,None]*np.exp(1j*angle)+shift).ravel())
                     .reshape(len(r),len(angle)).mean(axis=1) for shift in offsets])


def scan(out):
    sizes = json.loads((out/'selected.json').read_text())
    designs = stacks(sizes)
    offsets = np.arange(13)*.0125
    rows = []
    for w in PROBE:
        fine, partial = angular_scan(w,designs,offsets,1)
        coarse, _ = angular_scan(w,designs,offsets,0)
        point = point_average(w,offsets)
        for i,shape in enumerate([*designs,'vacuum']):
            for j,offset in enumerate(offsets):
                rows.append(dict(w=w,shape=shape,offset_y=offset,
                                 apparent_angle_rad=offset*RE/(2*D),mean=fine[i,j],
                                 point_mean=point[j],ratio_to_point=fine[i,j]/point[j],
                                 retention_of_on_axis=fine[i,j]/fine[i,0],
                                 grid_change=abs(coarse[i,j]/fine[i,j]-1),
                                 modal_change=abs(partial[i,j]/fine[i,j]-1)))
    records(out/'angular_scan.csv',rows)


if __name__=='__main__':
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    scan(parser.parse_args().run)
