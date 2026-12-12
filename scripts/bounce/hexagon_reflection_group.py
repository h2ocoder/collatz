"""Check numerically that the reflections in the six sides of a regular hexagon
generate a DISCRETE group of plane isometries (so the hexagon billiard unfolds
to a flat torus = plane / translation sublattice; Gutkin's 'almost integrable'
class), and identify the translation sublattice and the linear-part group.

Method: represent isometries as 3x3 homogeneous matrices, close the set under
composition with the generators up to word length L, collect (a) distinct
linear parts, (b) translations (identity linear part), and check that the
translations form a lattice by comparing with Z-combinations of the two
shortest ones.
"""
import numpy as np, itertools

# flat-top regular hexagon with circumradius 1, centred at origin
verts = [np.array([np.cos(np.pi/3*k), np.sin(np.pi/3*k)]) for k in range(6)]
def reflection(p, q):
    d = q - p; d = d/np.linalg.norm(d); n = np.array([-d[1], d[0]])
    R = np.eye(2) - 2*np.outer(n, n)
    t = 2*np.dot(p, n)*n
    M = np.eye(3); M[:2,:2] = R; M[:2,2] = t
    return M
gens = [reflection(verts[k], verts[(k+1)%6]) for k in range(6)]

def key(M): return tuple(np.round(M[:2,:].ravel(), 6))
elems = {key(np.eye(3)): np.eye(3)}
frontier = [np.eye(3)]
for L in range(1, 9):
    new = []
    for M in frontier:
        for g in gens:
            P = g @ M
            k = key(P)
            if k not in elems:
                elems[k] = P; new.append(P)
    frontier = new
    print(f"word length <= {L}: {len(elems)} distinct isometries")
lin = {tuple(np.round(M[:2,:2].ravel(),6)) for M in elems.values()}
print("distinct linear parts:", len(lin), "(D3 has 6)")
trans = np.array([M[:2,2] for M in elems.values() if np.allclose(M[:2,:2], np.eye(2))])
trans = trans[np.argsort(np.linalg.norm(trans, axis=1))]
nz = trans[np.linalg.norm(trans, axis=1) > 1e-9]
v1 = nz[0]
v2 = next(v for v in nz if abs(np.cross(v1, v)) > 1e-6)
B = np.column_stack([v1, v2])
coords = np.linalg.solve(B, trans.T).T
print("shortest translations:", np.round(v1,4), np.round(v2,4), " |v1|,|v2| =", round(np.linalg.norm(v1),4), round(np.linalg.norm(v2),4),
      " angle(deg) =", round(np.degrees(np.arccos(np.dot(v1,v2)/np.linalg.norm(v1)/np.linalg.norm(v2))),2))
print("all", len(trans), "translations are integer combinations of v1,v2:", np.allclose(coords, np.round(coords), atol=1e-6))
# hexagon area vs fundamental cell area -> number of hexagon copies per torus
hex_area = 3*np.sqrt(3)/2
cell = abs(np.linalg.det(B))
print(f"torus area / hexagon area = {cell/hex_area:.4f}")
