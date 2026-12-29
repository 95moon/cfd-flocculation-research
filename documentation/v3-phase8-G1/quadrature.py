"""Approximate fixed-region overlap on the native vertically extruded cells."""
import numpy as np

def overlap(P,F,S,C,owner,neighbour,faces,regions,order=6):
    n=len(C)
    bottom=np.full(n,-1)
    horizontal=np.flatnonzero(np.abs(S[:,2])>0.999999*np.linalg.norm(S,axis=1))
    for cells in (owner,neighbour):
        indices=horizontal[horizontal<len(cells)]
        ids=cells[indices]
        below=F[indices,2]<C[ids,2]
        bottom[ids[below]]=indices[below]
    assert bottom.min()>=0
    # Equivalent to tiled equal-area subtriangles and equal-height sublayers.
    uv=[]
    for i in range(order):
        for j in range(order-i):
            uv.append(((i+1/3)/order,(j+1/3)/order))
            if i+j<order-1:uv.append(((i+2/3)/order,(j+2/3)/order))
    bary=np.array(uv);zz=(np.arange(order)+.5)/order
    result={name:np.zeros(n) for name in regions(C[:1])}
    for start in range(0,n,1200):
        ids=np.arange(start,min(n,start+1200))
        face=[faces[bottom[i]] for i in ids]
        for count in (3,4):
            ix=np.array([k for k,f in enumerate(face) if len(f)==count],dtype=int)
            if not len(ix):continue
            poly=P[np.array([face[k] for k in ix])]
            area=np.linalg.norm(S[bottom[ids[ix]]],axis=1)
            dz=2*(C[ids[ix],2]-poly[:,0,2])
            for i in range(1,count-1):
                v=poly[:,i]-poly[:,0];w=poly[:,i+1]-poly[:,0]
                fraction=np.linalg.norm(np.cross(v,w),axis=1)/(2*area)
                pp=poly[:,None,0,:]+v[:,None,:]*bary[None,:,0,None]+w[:,None,:]*bary[None,:,1,None]
                samples=np.broadcast_to(pp[:,:,None,:],(len(ix),len(bary),len(zz),3)).copy()
                samples[:,:,:,2]+=dz[:,None,None]*zz[None,None,:]
                for name,mask in regions(samples.reshape(-1,3)).items():
                    result[name][ids[ix]]+=fraction*mask.reshape(len(ix),-1).mean(axis=1)
    return result
