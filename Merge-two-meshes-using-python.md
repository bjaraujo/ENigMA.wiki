
### Merge two meshes and saving merged mesh in Gmsh format ###

```
from ENigMA import ENigMA

posGmsh = ENigMA.CPosGmshDouble()
 
pdeField1 = ENigMA.CPdeFieldDouble()
pdeField2 = ENigMA.CPdeFieldDouble()

posGmsh.load(pdeField1, "mesh1.msh")
posGmsh.load(pdeField2, "mesh2.msh")

pdeField1.mesh().addMesh(pdeField2.mesh())
pdeField1.mesh().mergeNodes(1E-6)

posGmsh.save(pdeField1, "mesh_merged.msh", "tris")
```
