import numpy as np
# Qi-Wu-Zhang model, gapped, L x L torus; region = square of side l; sigma^2 against the trace norm and the boundary
def proj(L, m):
    k = 2*np.pi*np.arange(L)/L; kx, ky = np.meshgrid(k, k, indexing="ij")
    d = np.stack([np.sin(kx), np.sin(ky), m+np.cos(kx)+np.cos(ky)]); n = d/np.sqrt((d**2).sum(0))
    s = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]], complex)
    P = 0.5*(np.eye(2)[:,:,None,None] - np.einsum("aij,axy->ijxy", s, n))
    return np.fft.ifft2(P, axes=(2,3))           # P(z), z = x - y
L = 40
for m in (-1.0, -3.0):
    G = proj(L, m)
    for l in (3, 5, 7, 9, 11):
        X = np.array([(a,b) for a in range(l) for b in range(l)]); D = X[:,None]-X[None]
        A = G[:,:,D[...,0]%L, D[...,1]%L].transpose(2,0,3,1).reshape(2*l*l, 2*l*l)
        lam = np.clip(np.linalg.eigvalsh(A), 1e-15, 1-1e-15); s = lam*(1-lam); u = np.log((1-lam)/lam)
        sig = (s*u**2).sum(); tr = np.sqrt(s).sum()
        # sum of |P(x,y)| over x in A, y outside
        a = np.abs(G).sum((0,1)); tot = sum(a.sum() - a[(x[0]-X[:,0])%L, (x[1]-X[:,1])%L].sum() for x in X)
        print(m, l, "sigma2/boundary %.4f" % (sig/(4*l)), "tracenorm/boundary %.4f" % (tr/(4*l)), "sum|P|/boundary %.3f" % (tot/(4*l)), "bound ok", sig <= 16*np.exp(-2)*tr <= 16*np.exp(-2)*tot)
